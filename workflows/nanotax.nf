/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

include { MULTIQC                } from '../modules/nf-core/multiqc/main'

include { BASECALLING            } from '../subworkflows/local/basecalling/main'
include { PREPARE_REFERENCES     } from '../subworkflows/local/prepare_references/main'
include { QUALITY_CONTROL        } from '../subworkflows/local/quality_control/main'
include { TAXONOMIC_ASSIGNMENT   } from '../subworkflows/local/taxonomic_assignment/main'

include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_nanotax_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
 */

workflow NANOTAX {
    take:
    ch_reads                    // channel: [ val(meta), path(fastq) ]
    ch_barcodes                 // channel: [ val(meta), val(barcode) ]
    ch_plan                     // channel: val(assignment)
    ch_metadata                 // channel: val(list of metadata rows)
    ch_markers                  // channel: val(map of marker to geometry)
    pod5_dir                    //    path: POD5 directory to basecall, or null
    barcoding_kit               // string: dorado barcoding kit
    qscore_filter               // integer: quality floor before demultiplexing, 0 to leave it to the marker
    subsample_reads             // integer: reads to draw at random, 0 to keep all of them
    min_reads                   // integer: depth below which a sample is excluded
    reference_cache             //    path: references built by an earlier run, or null
    taxon_groups                //    path: the taxon group table
    min_identity                //   float: identity floor for an alignment to be considered
    bitscore_margin             //   float: how far below the best bitscore a hit still counts
    species_margin              //   float: the wider margin whose hits must agree on a species
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    // Basecalling, when the samplesheet gives barcodes
    def ch_all_reads = ch_reads
    if (pod5_dir) {
        BASECALLING(
            channel.value([[id: 'reads'], file(pod5_dir, checkIfExists: true, type: 'dir')]),
            ch_barcodes,
            barcoding_kit,
            qscore_filter,
        )
        ch_all_reads = ch_reads.mix(BASECALLING.out.reads)
    }

    QUALITY_CONTROL(ch_all_reads, ch_markers, subsample_reads, min_reads)

    PREPARE_REFERENCES(ch_plan, reference_cache, taxon_groups)

    // .first() makes it a value channel; as a queue it would pair with only one assignment
    def ch_depths = QUALITY_CONTROL.out.depth
        .collectFile(name: 'depth.tsv', seed: "sample\tmarker\treads\tanalysed\tkept\n", sort: true)
        .first()

    TAXONOMIC_ASSIGNMENT(
        QUALITY_CONTROL.out.reads,
        PREPARE_REFERENCES.out.references,
        ch_depths,
        ch_metadata.map { rows -> rows ? file(params.metadata) : [] },
        min_identity,
        bitscore_margin,
        species_margin,
    )

    ch_multiqc_files = QUALITY_CONTROL.out.reports

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [process[process.lastIndexOf(':') + 1..-1], "  ${tool}: ${version}"]
        }
        .groupTuple(by: 0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(topic_versions.versions_file)
        .mix(topic_versions_string)
        .collectFile(
            name: 'nanotax_software_mqc_versions.yml',
            sort: true,
            newLine: true,
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))

    MULTIQC(
        ch_multiqc_files.flatten().toSortedList().map { files ->
            [
                [id: 'nanotax'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )

    emit:
    assignments = TAXONOMIC_ASSIGNMENT.out.assignments
    databases  = PREPARE_REFERENCES.out.published
    provenance = PREPARE_REFERENCES.out.provenance.collectFile(
        name: 'references.tsv',
        seed: "assignment\tassigner\tpreset\tscheme\torigin\tversion\n",
        sort: true,
    )
    qc_reads   = QUALITY_CONTROL.out.reads
    qc_reports = QUALITY_CONTROL.out.reports
    qc_depth   = ch_depths
    multiqc    = MULTIQC.out.report.map { _meta, report -> report }
    versions   = ch_collated_versions
}
