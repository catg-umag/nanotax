#!/usr/bin/env python3
"""Merge taxa a marker cannot separate into one synthetic node of an NCBI taxonomy dump."""

import argparse
import csv
import json
import shutil
from pathlib import Path

NO_RANK = "no rank"


def main():
    args = parse_arguments()

    nodes = read_nodes(args.taxdump / "nodes.dmp")
    groups = read_groups(args.groups, args.gene, args.scheme)

    args.output.mkdir(parents=True, exist_ok=True)
    mapping = {}

    if groups:
        # Above every taxid the dump has ever used, live or retired
        next_taxid = max_taxid(args.taxdump, nodes) + 1
        new_nodes = {}
        new_names = []
        for group in groups:
            taxid = next_taxid
            next_taxid += 1
            apply_group(group, taxid, nodes, new_nodes, new_names)
            # Members survive as assignable taxa, so readers must be able to fold them
            mapping[str(taxid)] = {
                "id": f"grp:{args.gene}/{args.scheme}/{group['name']}",
                "members": [str(m) for m in group["taxon_ids"]],
            }

        write_nodes(args.taxdump / "nodes.dmp", args.output / "nodes.dmp", nodes, new_nodes)
        write_names(args.taxdump / "names.dmp", args.output / "names.dmp", new_names)
        copied = {"nodes.dmp", "names.dmp"}
    else:
        copied = set()

    # Untouched files, above all merged.dmp and delnodes.dmp, which consumers read too
    for path in args.taxdump.iterdir():
        if path.is_file() and path.name not in copied:
            shutil.copy(path, args.output / path.name)

    args.mapping.write_text(json.dumps(mapping, indent=2, sort_keys=True) + "\n")


def apply_group(group, taxid, nodes, new_nodes, new_names):
    """Insert one group as a node at the members' rank, with the members as rankless children."""
    members = group["taxon_ids"]

    missing = [m for m in members if m not in nodes]
    if missing:
        raise SystemExit(
            f"Taxon group '{group['name']}' names taxa absent from the taxonomy: "
            f"{', '.join(str(m) for m in missing)}"
        )

    ranks = {nodes[m]["rank"] for m in members}
    if len(ranks) > 1:
        raise SystemExit(
            f"Taxon group '{group['name']}' mixes ranks ({', '.join(sorted(ranks))}). "
            "A group stands in for its members at one rank, so they must share it."
        )
    rank = ranks.pop()

    # Only siblings: otherwise the ranks between them and their common ancestor would vanish from their lineages
    parents = {nodes[m]["parent"] for m in members}
    if len(parents) > 1:
        raise SystemExit(
            f"Taxon group '{group['name']}' names taxa under {len(parents)} different "
            "parents. Merging them would drop the ranks between them and their common "
            "ancestor; only siblings can be grouped."
        )
    parent = parents.pop()
    if parent in members:
        raise SystemExit(
            f"Taxon group '{group['name']}' includes the parent of another of its members; "
            "grouping them would make the taxonomy cyclic."
        )

    # Inherits the parent's division and genetic code
    new_nodes[taxid] = dict(nodes[parent], parent=parent, rank=rank)
    new_names.append((taxid, group["name"]))
    for member in members:
        nodes[member] = {**nodes[member], "parent": taxid, "rank": NO_RANK}
    # Visible to later groups, which may name it as a parent
    nodes[taxid] = new_nodes[taxid]


def max_taxid(taxdump, nodes):
    """The largest taxid the dump uses anywhere, including merged and deleted ones."""
    largest = max(nodes)
    for name in ("merged.dmp", "delnodes.dmp"):
        path = taxdump / name
        if not path.exists():
            continue
        with path.open() as handle:
            for line in handle:
                fields = [f.strip(" \t|\n") for f in line.split("\t|")]
                largest = max(largest, *(int(f) for f in fields if f.isdigit()))
    return largest


def read_nodes(path):
    """Parent and rank, plus the remaining columns so a synthetic node can inherit them."""
    nodes = {}
    with path.open() as handle:
        for line in handle:
            fields = line.split("\t|")
            nodes[int(fields[0])] = {
                "parent": int(fields[1]),
                "rank": fields[2].strip(),
                "rest": fields[3:],
            }
    return nodes


def write_nodes(source, destination, nodes, new_nodes):
    with source.open() as handle, destination.open("w") as out:
        for line in handle:
            fields = line.split("\t|")
            taxid = int(fields[0])
            node = nodes[taxid]
            fields[1] = f"\t{node['parent']}"
            fields[2] = f"\t{node['rank']}"
            out.write("\t|".join(fields))
        for taxid, node in sorted(new_nodes.items()):
            fields = [f"{taxid}", f"\t{node['parent']}", f"\t{node['rank']}"] + node["rest"]
            out.write("\t|".join(fields))


def write_names(source, destination, new_names):
    with source.open() as handle, destination.open("w") as out:
        shutil.copyfileobj(handle, out)
        for taxid, name in sorted(new_names):
            out.write(f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")


def read_groups(path, gene, scheme):
    with path.open() as handle:
        return [
            {"name": row["name"], "taxon_ids": [int(t) for t in row["taxon_ids"].split(";")]}
            for row in csv.DictReader(handle)
            if row["gene"] == gene and row["scheme"] == scheme
        ]


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxdump", type=Path, required=True, help="NCBI taxonomy dump directory")
    parser.add_argument("--groups", type=Path, required=True, help="Taxon group table")
    parser.add_argument("--gene", required=True, help="Gene the reference is built for")
    parser.add_argument("--scheme", required=True, help="Taxonomy scheme of the reference")
    parser.add_argument("--output", type=Path, required=True, help="Patched taxonomy dump")
    parser.add_argument("--mapping", type=Path, required=True, help="Synthetic taxid to group id")
    return parser.parse_args()


if __name__ == "__main__":
    main()
