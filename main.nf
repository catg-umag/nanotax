#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    catg-umag/nanotax
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/catg-umag/nanotax
----------------------------------------------------------------------------------------
*/

include { NANOTAX                 } from './workflows/nanotax'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_nanotax_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_nanotax_pipeline'

params {
    // Samplesheet: sample, marker, an optional run, and either a fastq or a barcode
    input: Path?

    // Sample metadata: a sample column plus any number of free-form columns
    metadata: Path?

    // Assignment plan; without it, EMU runs against its default database
    references: Path?

    // POD5 directory, required when the samplesheet gives barcodes
    dorado_pod5_dir: Path?

    // Basecalling
    dorado_basecalling_gpus: Integer = 1
    dorado_basecalling_model: String = 'hac'
    // Quality floor before demultiplexing; 0 leaves it to the marker's window
    dorado_qscore_filter: Integer = 0
    dorado_barcoding_kit: String = 'SQK-16S114-24'

    // Reads to draw at random after filtering; 0 keeps all
    subsample_reads: Integer = 0

    // Reads after quality control below which a sample is excluded
    min_reads: Integer = 5000

    // Identity an alignment must reach to be considered
    mmseqs2_min_identity: Float = 0.85

    // Share of the read an alignment must span; a short high-identity hit says little
    mmseqs2_min_coverage: Float = 0.7

    // How far below a read's best bitscore a hit still enters its common ancestor
    mmseqs2_bitscore_margin: Float = 0.01

    // A species call also needs every hit within this margin to agree
    mmseqs2_species_margin: Float = 0.015

    // Amplicon geometry: marker, gene, min_length, max_length, min_qscore
    markers: Path = "${projectDir}/assets/markers.csv"

    // Taxa a marker cannot separate, merged into a reference when it is built
    taxon_groups: Path = "${projectDir}/assets/taxon_groups.csv"

    // References built by an earlier run, reused instead of rebuilt
    reference_cache: Path?

    // Metadata columns to compare samples by, comma-separated
    comparison_factors: String?

    // Model formula for differential abundance; required with two or more comparison factors
    da_formula: String?

    // MultiQC options
    multiqc_config: Path?
    multiqc_title: String?
    multiqc_logo: Path?
    multiqc_methods_description: Path?
    max_multiqc_email_size: String = '25.MB'

    // Boilerplate options
    email: String?
    email_on_fail: String?
    plaintext_email: Boolean = false
    monochrome_logs: Boolean = false
    help: Boolean = false
    help_full: Boolean = false
    show_hidden: Boolean = false
    version: Boolean = false
    // Off: the schema check flags reference_catalog, which is internal config. Ranges are checked in validateInput.
    validate_params: Boolean = false
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    NANOTAX(
        PIPELINE_INITIALISATION.out.reads,
        PIPELINE_INITIALISATION.out.barcodes,
        PIPELINE_INITIALISATION.out.plan,
        PIPELINE_INITIALISATION.out.metadata,
        PIPELINE_INITIALISATION.out.markers,
        params.dorado_pod5_dir,
        params.dorado_barcoding_kit,
        params.dorado_qscore_filter,
        params.subsample_reads,
        params.min_reads,
        params.reference_cache,
        params.taxon_groups,
        params.mmseqs2_min_identity,
        params.mmseqs2_bitscore_margin,
        params.mmseqs2_species_margin,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )

    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NANOTAX.out.multiqc,
    )

    publish:
    assignments = NANOTAX.out.assignments
    databases  = NANOTAX.out.databases
    provenance = NANOTAX.out.provenance
    qc_reads   = NANOTAX.out.qc_reads
    qc_reports = NANOTAX.out.qc_reports
    qc_depth   = NANOTAX.out.qc_depth
    multiqc    = NANOTAX.out.multiqc
    versions   = NANOTAX.out.versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    OUTPUT LAYOUT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

output {
    // Same layout as --reference_cache, so a cache is a plain copy
    databases {
        path { meta, _files -> "databases/${meta.assigner}/${meta.preset}" }
        mode 'copy'
    }

    assignments {
        path { meta, _dir -> "assignments/${meta.marker}" }
    }

    provenance {
        path 'pipeline_info'
    }

    qc_reads {
        path { meta, _fastq -> "qc/reads/${meta.marker}" }
    }

    qc_reports {
        path 'qc/reports'
    }

    qc_depth {
        path 'qc'
    }

    multiqc {
        path 'multiqc'
    }

    versions {
        path 'pipeline_info'
    }
}
