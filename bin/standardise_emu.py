#!/usr/bin/env python3
"""Turn EMU's abundance report into the Assignment tables."""

import argparse
import csv
from pathlib import Path

from assignment_tables import (
    identity_of,
    read_depths,
    sample_of,
    write_assignment,
)

# EMU's rows for mass it did not attribute to a taxon, counted as unassigned
NOT_PLACED = {"unmapped", "mapped_unclassified", "mapped_filtered"}


def main():
    args = parse_arguments()

    depths = read_depths(args.depths, args.marker)
    native = read_native_ids(args.taxonomy, args.ladder)
    counts, lineages, described = {}, {}, {}

    for path in args.reports:
        sample = sample_of(path, "_rel-abundance.tsv")
        if sample not in depths:
            raise SystemExit(f"{path} is for '{sample}', which quality control did not report a depth for")
        for feature, reads, lineage in read_report(path, args.ladder):
            if sample in counts.setdefault(feature, {}):
                raise SystemExit(
                    f"{path} reports '{feature}' more than once. EMU gives a taxon one row, so "
                    "two means the report is not what it claims to be."
                )
            counts[feature][sample] = reads
            if described.setdefault(feature, lineage) != lineage:
                raise SystemExit(
                    f"'{feature}' is reported as '{lineage}' in {path} and as "
                    f"'{described[feature]}' elsewhere. One identifier cannot be two taxa."
                )
            lineages.setdefault(feature, lineage_rows(lineage, args.ladder, native))

    write_assignment(
        args.outdir,
        counts,
        lineages,
        sorted(depths),
        depths,
        identity_of(args, {}, args.manifest),
        args.metadata,
        {sample_of(p, "_rel-abundance.tsv") for p in args.reports},
    )


def read_report(path, ladder):
    """EMU's report rows for taxa. Unplaced rows are skipped as the writer derives unassigned from depth."""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if "estimated counts" not in columns:
            raise SystemExit(
                f"{path} has no 'estimated counts' column. EMU reports relative abundance "
                "unless it is run with --keep-counts, and an Abundance Table holds reads."
            )
        shape = lineage_shape(columns, ladder, path)
        for row in reader:
            if row["tax_id"] in NOT_PLACED:
                continue
            yield row["tax_id"], float(row["estimated counts"]), ";".join(trim(shape(row)))


def lineage_rows(lineage, ladder, native):
    """Rank rows for a lineage.
    IDS are the database's, else the path (a bare name conflates same-named genera).
    """
    names = trim(field.strip() for field in lineage.split(";"))
    if len(names) > len(ladder):
        raise SystemExit(
            f"'{lineage}' has {len(names)} ranks and the declared ladder has {len(ladder)} "
            f"({', '.join(ladder)}). The reference and the catalog disagree about its shape."
        )

    rows = []
    for index, name in enumerate(names):
        if not name:
            continue
        path = ";".join(names[: index + 1])
        rows.append(
            {
                "rank_index": index + 1,
                "rank": ladder[index],
                "taxon_id": native.get(path, path),
                "taxon": binomial(names, index, ladder),
            }
        )
    return rows


def read_native_ids(taxonomy, ladder):
    """EMU's own identifier for every lineage its database describes."""
    if not taxonomy or not taxonomy.exists():
        return {}
    native = {}
    with taxonomy.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        shape = lineage_shape(reader.fieldnames or [], ladder, taxonomy)
        for row in reader:
            path = trim(shape(row))
            if path:
                native.setdefault(";".join(path), row["tax_id"])
    return native


def lineage_shape(columns, ladder, where):
    """Read a lineage from a single `lineage` column or one column per rank, ordered by the ladder."""
    if "lineage" in columns:
        return lambda row: [field.strip() for field in row["lineage"].split(";")]
    missing = [rank for rank in ladder if rank not in columns]
    if missing:
        raise SystemExit(
            f"{where} has neither a 'lineage' column nor one for {', '.join(missing)}. "
            f"It holds {', '.join(columns)}, and the declared ladder is {', '.join(ladder)}."
        )
    return lambda row: [(row[rank] or "").strip() for rank in ladder]


def trim(fields):
    """Trailing empty fields are how EMU says an entry stops short of the finest rank."""
    fields = list(fields)
    while fields and not fields[-1]:
        fields.pop()
    return fields


def binomial(names, index, ladder):
    """Prefix a bare species epithet with its genus."""
    name = names[index]
    if ladder[index] != "species" or "genus" not in ladder:
        return name
    genus = names[ladder.index("genus")] if ladder.index("genus") < len(names) else ""
    if not genus or name == genus or name.startswith(f"{genus} "):
        return name
    return f"{genus} {name}"


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, nargs="+", required=True, help="EMU abundance reports")
    parser.add_argument("--depths", type=Path, required=True, help="qc/depth.tsv")
    parser.add_argument("--metadata", type=Path, help="Sample metadata sheet")
    parser.add_argument("--manifest", type=Path, help="The reference's manifest")
    parser.add_argument("--taxonomy", type=Path, help="The database's taxonomy.tsv, for its own identifiers")
    parser.add_argument("--ladder", required=True, type=lambda s: s.split(","))
    parser.add_argument("--assignment", required=True)
    parser.add_argument("--marker", required=True)
    parser.add_argument("--gene", required=True)
    parser.add_argument("--scheme", required=True)
    parser.add_argument("--pipeline-version", dest="pipeline_version", default="unknown")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.set_defaults(assigner="emu")
    return parser.parse_args()


if __name__ == "__main__":
    main()
