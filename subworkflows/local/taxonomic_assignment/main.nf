include { EMU_ABUNDANCE       } from '../../../modules/nf-core/emu/abundance/main'
include { MMSEQS_EASYSEARCH   } from '../../../modules/nf-core/mmseqs/easysearch/main'

include { STANDARDISE_EMU     } from '../../../modules/local/standardise_emu/main'
include { STANDARDISE_MMSEQS2 } from '../../../modules/local/standardise_mmseqs2/main'

workflow TAXONOMIC_ASSIGNMENT {
    take:
    ch_reads        // channel: [ val(meta), path(fastq) ]
    ch_references   // channel: [ val(row), path(db), path(manifest), path(lineages) ]
    ch_depths       // channel: path(depth.tsv)
    ch_metadata     // channel: path(metadata) or an empty list
    min_identity    // float:   identity floor for an alignment to be considered
    bitscore_margin // float: how far below the best bitscore a hit still counts
    species_margin  // float: the wider margin whose hits must agree on a species

    main:

    def ch_mmseqs = ch_references.filter { row, _db, _manifest, _lineages -> row.assigner == 'mmseqs2' }

    // MMseqs2 output has no lineage, so the reference must; fail here rather than in the task
    ch_mmseqs
        .filter { _row, _db, _manifest, lineages -> !lineages }
        .subscribe { row, _db, _m, _l ->
            error(
                "The reference behind '${row.assignment}' carries no lineages.tsv, so there is nothing to build a taxonomy from. " +
                "A reference built by this pipeline has one; a cached or hand-supplied one from before it did needs rebuilding."
            )
        }

    // Cross product of a marker's samples with the plan rows serving it, joined on marker
    def ch_searches = ch_reads
        .map { meta, fastq -> [meta.marker, meta, fastq] }
        .combine(
            ch_mmseqs.map { row, db, manifest, lineages -> [row.marker, row, db, manifest, lineages] },
            by: 0
        )
        .multiMap { _marker, meta, fastq, row, db, _manifest, _lineages ->
            def assigned = meta + [
                id: "${meta.id}__${row.assignment}".toString(),
                assignment: row.assignment,
                assigner: row.assigner,
            ]
            reads: [assigned, fastq]
            db: [assigned, db]
        }

    MMSEQS_EASYSEARCH(ch_searches.reads, ch_searches.db)

    // Sorted so -resume survives; keyed by marker too, as one plan row expands to every marker of its gene
    def ch_by_assignment = MMSEQS_EASYSEARCH.out.tsv
        .map { meta, tsv -> [[meta.marker, meta.assignment], tsv] }
        .groupTuple(sort: true)
        .join(
            ch_mmseqs.map { row, _db, manifest, lineages -> [[row.marker, row.assignment], row, manifest, lineages] }
        )
        .map { _key, hits, row, manifest, lineages ->
            [assignmentMeta(row), hits, lineages, manifest]
        }

    STANDARDISE_MMSEQS2(ch_by_assignment, ch_depths, ch_metadata, min_identity, bitscore_margin, species_margin)

    //
    // EMU, which ships its databases prebuilt and reads them directly
    //
    def ch_emu = ch_references.filter { row, _db, _manifest, _lineages -> row.assigner == 'emu' }

    def ch_emu_searches = ch_reads
        .map { meta, fastq -> [meta.marker, meta, fastq] }
        .combine(ch_emu.map { row, db, _manifest, _lineages -> [row.marker, row, db] }, by: 0)
        .multiMap { _marker, meta, fastq, row, db ->
            def assigned = meta + [
                id: "${meta.id}__${row.assignment}".toString(),
                assignment: row.assignment,
                assigner: row.assigner,
            ]
            reads: [assigned, fastq]
            db: db
        }

    EMU_ABUNDANCE(ch_emu_searches.reads, ch_emu_searches.db)

    def ch_emu_by_assignment = EMU_ABUNDANCE.out.report
        .map { meta, report -> [[meta.marker, meta.assignment], report] }
        .groupTuple(sort: true)
        .join(ch_emu.map { row, db, manifest, _lineages -> [[row.marker, row.assignment], row, manifest, db] })
        .map { _key, reports, row, manifest, db -> [assignmentMeta(row), reports, manifest, db] }

    STANDARDISE_EMU(ch_emu_by_assignment, ch_depths, ch_metadata)

    emit:
    assignments = STANDARDISE_MMSEQS2.out.assignment.mix(STANDARDISE_EMU.out.assignment)
}

// Ladder and scheme come from the reference: they belong to the taxonomy, not the tool
def assignmentMeta(row) {
    return [
        id: row.assignment,
        assignment: row.assignment,
        assigner: row.assigner,
        marker: row.marker,
        gene: row.gene,
        scheme: row.reference.scheme,
        ladder: row.ladder,
    ]
}
