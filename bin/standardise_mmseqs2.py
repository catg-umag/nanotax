#!/usr/bin/env python3
"""
Turn MMseqs2 alignments into the Assignment tables.

A read resolves to the common ancestor of the taxa hit within a margin of its best bitscore.
A species call also needs the taxa within a wider margin to agree, or the read stays at genus.
"""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from assignment_tables import (
    UNASSIGNED,
    identity_of,
    read_depths,
    sample_of,
    write_assignment,
)


def main():
    args = parse_arguments()

    groups, members = read_groups(args.taxon_groups)
    taxonomy = Taxonomy(args.lineages, args.ladder, groups)
    depths = read_depths(args.depths, args.marker)

    counts = defaultdict(lambda: defaultdict(float))
    for path in args.hits:
        sample = sample_of(path, ".tsv")
        if sample not in depths:
            raise SystemExit(f"{path} is for '{sample}', which quality control did not report a depth for")
        resolved = resolve(path, args.min_identity, args.bitscore_margin, args.species_margin)
        for (candidates, species_candidates), reads in resolved.items():
            counts[taxonomy.feature_of(candidates, species_candidates)][sample] += reads

    # A candidate set that reached no rank the ladder names is not a Feature; its reads are
    # unassigned, and the shared writer counts them from the sample's depth.
    counts.pop(UNASSIGNED, None)
    lineages = {feature: taxonomy.rows_for(feature) for feature in counts}

    write_assignment(
        args.outdir,
        counts,
        lineages,
        sorted(depths),
        depths,
        identity_of(args, members, args.manifest),
        args.metadata,
        {sample_of(p, ".tsv") for p in args.hits},
    )


def resolve(path, min_identity, margin, species_margin):
    # Counted per distinct candidate set so the common ancestor is not recomputed per read
    counts = defaultdict(float)
    for _, hits in group_by_read(path, min_identity):
        best = max(bits for bits, _ in hits)

        def within(m):
            return frozenset(taxid for bits, taxid in hits if bits >= (1.0 - m) * best)

        counts[(within(margin), within(species_margin))] += 1.0
    return counts


def group_by_read(path, min_identity):
    """Gather each read's hits; MMseqs2 writes a query's alignments together, so the file is streamed."""
    current, hits, seen = None, [], set()
    with path.open() as handle:
        for row in csv.reader(handle, delimiter="\t"):
            # query, target, pident, bits, taxid: --format-output in conf/modules.config
            if len(row) < 5:
                continue
            read, identity, bits, taxid = row[0], float(row[2]), float(row[3]), int(row[4])
            if identity < min_identity * 100:
                continue
            if read != current:
                if hits:
                    yield current, hits
                if read in seen:
                    raise SystemExit(
                        f"{path} returns to read '{read}' after leaving it, so its alignments "
                        "are not contiguous and would be resolved as if they were two reads."
                    )
                seen.add(read)
                current, hits = read, []
            hits.append((bits, taxid))
    if hits:
        yield current, hits


class Taxonomy:
    def __init__(self, path, ladder, groups):
        self.ladder = ladder
        self.groups = groups
        self.positions = {rank: index for index, rank in enumerate(ladder, start=1)}
        self.parents, self.ranks, self.names = {}, {}, {}
        with path.open() as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                taxid = int(row["taxon_id"])
                self.parents[taxid] = int(row["parent_id"])
                self.ranks[taxid] = row["rank"]
                self.names[taxid] = row["taxon"]
        self._lineages = {}
        self._resolved = {}

    def lineage(self, taxid):
        if taxid not in self._lineages:
            chain, seen = [], set()
            current = taxid
            while current in self.parents and current not in seen:
                chain.append(current)
                seen.add(current)
                if self.parents[current] == current:
                    break
                current = self.parents[current]
            self._lineages[taxid] = chain[::-1]
        return self._lineages[taxid]

    def common_ancestor(self, taxids):
        # A candidate the taxonomy does not know (taxid 0) could sit anywhere, so no ancestor is safe
        if not taxids or any(t not in self.parents for t in taxids):
            return None
        lineages = [self.lineage(t) for t in taxids]
        shared = lineages[0]
        for lineage in lineages[1:]:
            length = 0
            while length < min(len(shared), len(lineage)) and shared[length] == lineage[length]:
                length += 1
            shared = shared[:length]
        return shared[-1] if shared else None

    def feature_of(self, candidates, species_candidates):
        """Common ancestor of the candidates at the finest ladder rank.
        A Taxon Group member reports the group's id.
        """
        key = (candidates, species_candidates)
        if key not in self._resolved:
            taxid = self._nearest_named(self.common_ancestor(candidates))
            # Sibling species references differ by about 1%, and a poor one loses to its neighbour
            if self.ranks.get(taxid) == "species":
                if self._nearest_named(self.common_ancestor(species_candidates)) != taxid:
                    taxid = self._nearest_named(self.lineage(taxid)[-2])
            self._resolved[key] = taxid
        taxid = self._resolved[key]
        if taxid is None:
            return UNASSIGNED
        return self.groups.get(str(taxid), str(taxid))

    def _nearest_named(self, taxid):
        """Nearest ancestor on the ladder, since NCBI has many rankless nodes."""
        if taxid is None:
            return None
        for ancestor in reversed(self.lineage(taxid)):
            if self.ranks.get(ancestor) in self.positions:
                return ancestor
        return None

    def rows_for(self, feature):
        taxid = self._taxid_of(feature)
        if taxid is None:
            return []
        rows = []
        for ancestor in self.lineage(taxid):
            rank = self.ranks.get(ancestor)
            if rank in self.positions:
                name = self.groups.get(str(ancestor), self.names.get(ancestor, str(ancestor)))
                label = self.names.get(ancestor, str(ancestor))
                rows.append(
                    {
                        "rank_index": self.positions[rank],
                        "rank": rank,
                        "taxon_id": name if name.startswith("grp:") else str(ancestor),
                        "taxon": label,
                    }
                )
        return rows

    def _taxid_of(self, feature):
        if feature == UNASSIGNED:
            return None
        for synthetic, identifier in self.groups.items():
            if identifier == feature:
                return int(synthetic)
        return int(feature) if feature.isdigit() else None


def read_groups(path):
    """Map a reference's synthetic Taxon Group ids to group ids and members.
    Synthetic ids change on rebuild.
    """
    if not path or not path.exists():
        return {}, {}
    recorded = json.loads(path.read_text()).get("taxon_groups", {})
    return (
        {synthetic: entry["id"] for synthetic, entry in recorded.items()},
        {entry["id"]: entry["members"] for entry in recorded.values()},
    )


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hits", type=Path, nargs="+", required=True, help="One <sample>.tsv per sample")
    parser.add_argument("--lineages", type=Path, required=True, help="The reference's taxonomy")
    parser.add_argument("--depths", type=Path, required=True, help="qc/depth.tsv")
    parser.add_argument("--metadata", type=Path, help="Sample metadata sheet")
    parser.add_argument("--manifest", type=Path, help="The reference's manifest")
    parser.add_argument(
        "--taxon-groups", type=Path, dest="taxon_groups", help="Same manifest, read for its groups"
    )
    parser.add_argument("--ladder", required=True, type=lambda s: s.split(","))
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--marker", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--scheme", required=True)
    parser.add_argument("--pipeline-version", dest="pipeline_version", default="unknown")
    parser.add_argument("--min-identity", dest="min_identity", type=float, default=0.85)
    parser.add_argument("--bitscore-margin", dest="bitscore_margin", type=float, default=0.01)
    parser.add_argument("--species-margin", dest="species_margin", type=float, default=0.015)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.set_defaults(assigner="mmseqs2")
    return parser.parse_args()


if __name__ == "__main__":
    main()
