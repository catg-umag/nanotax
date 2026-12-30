#!/usr/bin/env python3
"""Reduce an NCBI taxonomy dump to the taxa a reference can assign, plus their ancestors."""

import argparse
import csv
from pathlib import Path


def main():
    args = parse_arguments()

    parents, ranks = read_nodes(args.taxdump / "nodes.dmp")
    merged = read_merged(args.taxdump / "merged.dmp")
    assigned = read_assigned(args.mapping, parents, merged)
    keep = closure(assigned, parents)
    # A retired taxid becomes a rankless child of its replacement, so it still has a lineage
    retired = {old: new for old, new in merged.items() if new in keep}
    names = read_names(args.taxdump / "names.dmp", keep)

    with args.output.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["taxon_id", "parent_id", "rank", "taxon"])
        for taxid in sorted(keep):
            writer.writerow([taxid, parents[taxid], ranks[taxid], names.get(taxid, f"taxon {taxid}")])
        for old, new in sorted(retired.items()):
            writer.writerow([old, new, "no rank", names.get(new, f"taxon {new}")])

    print(
        f"{len(keep)} taxa reachable from {len(assigned)} the reference assigns,"
        " plus {len(retired)} retired identifiers"
    )


def closure(taxids, parents):
    """Every taxon named by a sequence, and everything above it up to the root."""
    keep = set()
    for taxid in taxids:
        current = taxid
        while current not in keep:
            keep.add(current)
            following = parents.get(current, current)
            if following == current:
                break
            current = following
    return keep


def read_merged(path):
    """Retired taxids and what they became."""
    if not path.exists():
        return {}
    merged = {}
    with path.open() as handle:
        for line in handle:
            fields = [f.strip(" \t|\n") for f in line.split("\t|")]
            if len(fields) >= 2 and fields[0].isdigit() and fields[1].isdigit():
                merged[int(fields[0])] = int(fields[1])
    return merged


def read_assigned(mapping, parents, merged):
    """Taxa of the reference mapping, following merges: assigners report a retired taxon under its new id."""
    assigned, unknown = set(), 0
    with mapping.open() as handle:
        for line in handle:
            fields = line.split()
            if len(fields) < 2 or not fields[1].isdigit():
                continue
            taxid = merged.get(int(fields[1]), int(fields[1]))
            if taxid in parents:
                assigned.add(taxid)
            else:
                unknown += 1
    if unknown:
        print(f"{unknown} sequences name a taxon the taxonomy does not have, and are skipped")
    return assigned


def read_nodes(path):
    parents, ranks = {}, {}
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t|")
            taxid = int(fields[0])
            parents[taxid] = int(fields[1])
            ranks[taxid] = fields[2].strip()
    return parents, ranks


def read_names(path, keep):
    """Scientific names only."""
    names = {}
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t|")
            if fields[3].strip() != "scientific name":
                continue
            taxid = int(fields[0])
            if taxid in keep:
                names[taxid] = fields[1].strip()
    return names


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxdump", type=Path, required=True, help="NCBI taxonomy dump directory")
    parser.add_argument("--mapping", type=Path, required=True, help="Accession to taxon identifier")
    parser.add_argument("--output", type=Path, required=True, help="Lineage table to write")
    return parser.parse_args()


if __name__ == "__main__":
    main()
