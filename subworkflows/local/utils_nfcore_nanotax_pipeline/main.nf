//
// Subworkflow with functionality specific to the catg-umag/nanotax pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN   } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap        } from 'plugin/nf-schema'
include { samplesheetToList       } from 'plugin/nf-schema'
include { completionEmail         } from '../../nf-core/utils_nfcore_pipeline'
include { completionSummary       } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE   } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {
    take:
    version // boolean: Display version and exit
    validate_params // boolean: Validate parameters against the schema at runtime
    monochrome_logs // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir //  string: The output directory where the results will be saved
    input //    path: Path to input samplesheet
    help // boolean: Display help message and exit
    help_full // boolean: Show the full help message
    show_hidden // boolean: Show hidden parameters in the help message

    main:

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE(
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1,
    )

    //
    // Print help or the parameter summary
    //
    def command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN(
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        "",
        "",
        command,
        null,
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE(
        nextflow_cli_args
    )

    //
    // Read the sheets and check everything that spans more than one row or file
    //
    def marker_geometry = readMarkers(params.markers)
    def sample_rows = readSamplesheet(input)
    def metadata_rows = readMetadata(params.metadata)
    def plan_rows = readPlan(params.references, marker_geometry)

    validateInput(sample_rows, marker_geometry, metadata_rows, plan_rows)

    def barcoded = sample_rows.every { it.barcode }
    def assignments = plan_rows.collect { it.assignment }.unique()

    log.info(
        "Resolved ${sample_rows.size()} sample-marker-run row(s) over " +
        "${sample_rows.collect { it.meta.marker }.unique().size()} marker(s) into " +
        "${assignments.size()} assignment(s): ${assignments.join(', ')}"
    )

    // Plan rows for unused markers are dropped after validation, which reports them
    def used_markers = sample_rows.collect { it.meta.marker }.unique()
    def ch_reads = channel.fromList(barcoded ? [] : sample_rows.collect { [it.meta, it.fastq] })
    def ch_barcodes = channel.fromList(barcoded ? sample_rows.collect { [it.meta, it.barcode] } : [])
    def ch_plan = channel.fromList(plan_rows.findAll { it.marker in used_markers })
    def ch_metadata = channel.value(metadata_rows)
    def ch_markers = channel.value(marker_geometry)

    emit:
    reads    = ch_reads
    barcodes = ch_barcodes
    plan     = ch_plan
    metadata = ch_metadata
    markers  = ch_markers
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {
    take:
    email //  string: email address
    email_on_fail //  string: email address sent on pipeline failure
    plaintext_email // boolean: Send plain-text email instead of HTML
    outdir //    path: Path to output directory where results will be published
    monochrome_logs // boolean: Disable ANSI colour codes in log output
    multiqc_report //  string: Path to MultiQC report

    main:
    def summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def multiqc_reports = multiqc_report.toList()

    //
    // Completion email and summary
    //
    workflow.onComplete {
        if (email || email_on_fail) {
            completionEmail(
                summary_params,
                email,
                email_on_fail,
                plaintext_email,
                outdir,
                monochrome_logs,
                multiqc_reports.isBound() ? multiqc_reports.getVal() : [],
            )
        }

        completionSummary(monochrome_logs)
    }

    workflow.onError {
        log.error("Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting")
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    READING THE SHEETS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Amplicon geometry, keyed by marker
//
def readMarkers(markers_csv) {
    def rows = samplesheetToList(markers_csv, "${projectDir}/assets/schema_markers.json")
    return rows.collectEntries { row -> [(row[0].marker): row[0]] }
}

//
// Each entry is [meta, fastq, barcode]. nf-schema yields [] for a blank column; it becomes null here.
//
def readSamplesheet(input_csv) {
    if (!input_csv) {
        error("No samplesheet given. Pass one with --input.")
    }
    def rows = samplesheetToList(input_csv, "${projectDir}/assets/schema_input.json")
    return (0..<rows.size()).collect { i ->
        def (meta, fastq, barcode) = rows[i]
        def run = meta.run ?: null
        [
            // The line of the CSV, header included, so an error can point at it
            line: i + 2,
            meta: [
                id: (run ? "${meta.sample}_${meta.marker}_${run}" : "${meta.sample}_${meta.marker}").toString(),
                sample: meta.sample,
                marker: meta.marker,
                run: run,
            ],
            fastq: fastq ? resolveBeside(fastq, input_csv) : null,
            barcode: barcode ?: null,
        ]
    }
}

//
// A relative path resolves next to the sheet first, then the launch directory
//
def resolveBeside(path_str, sheet) {
    def beside = file(sheet).parent.resolve(path_str)
    return beside.exists() ? beside : file(path_str)
}

//
// Parsed directly: nf-schema would drop the free-form columns
//
def readMetadata(metadata_csv) {
    return metadata_csv ? file(metadata_csv, checkIfExists: true).splitCsv(header: true) : []
}

//
// One entry per plan row and marker it serves. Without a plan sheet, EMU runs against its default database.
//
def readPlan(references_csv, markers) {
    def rows = null
    if (references_csv) {
        rows = samplesheetToList(references_csv, "${projectDir}/assets/schema_references.json").collect { row ->
            def (meta, path) = row
            meta + [path: path ? resolveBeside(path, references_csv) : null]
        }
    }
    else {
        rows = [[assignment: 'emu-default', assigner: 'emu', preset: 'default', path: null]]
        log.info("No --references given; assigning with EMU against its default database.")
    }

    return rows.collectMany { row ->
        def preset = params.reference_catalog[row.assigner]?.get(row.preset)
        if (!preset) {
            return [row]
        }
        def served = markers.findAll { _name, marker -> marker.gene == preset.gene }
        // A row serving no marker is kept, so validation can report it
        served
            ? served.collect { name, _marker -> row + preset + [marker: name] }
            : [row + preset]
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    VALIDATION ACROSS ROWS AND FILES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Checks that span rows or files. All problems are reported together.
//
def validateInput(samples, markers, metadata, plan) {
    def errors = []
    def used_markers = samples.collect { it.meta.marker }.unique()

    // -- Reads --
    samples.findAll { !it.fastq && !it.barcode }.each { row ->
        errors << "Line ${row.line} of the samplesheet gives neither a fastq nor a barcode."
    }
    samples.findAll { it.fastq && it.barcode }.each { row ->
        errors << "Line ${row.line} of the samplesheet gives both a fastq and a barcode; give one."
    }
    samples.findAll { it.fastq && !it.fastq.exists() }.each { row ->
        errors << "Line ${row.line}: reads not found at '${row.fastq}'. A relative path is looked for next to the samplesheet first, then in the launch directory."
    }

    // -- Samplesheet against the markers sheet --
    def unknown_markers = used_markers - markers.keySet()
    if (unknown_markers) {
        errors << "Samplesheet uses markers absent from ${params.markers}: ${unknown_markers.join(', ')}"
    }
    markers.findAll { _name, m -> m.min_length > m.max_length }.each { name, m ->
        errors << "Marker '${name}' has a length window of ${m.min_length}-${m.max_length}, which excludes every read."
    }

    // -- Identities --
    def duplicate_ids = samples.collect { it.meta.id }.countBy { it }.findAll { _id, n -> n > 1 }
    duplicate_ids.each { id, _n ->
        errors << "Two samplesheet rows derive the same identity '${id}'. Sample, marker and run are joined with '_', so they cannot themselves contain one where that would collide."
    }
    def duplicate_barcodes = samples.findAll { it.barcode }.collect { it.barcode }.countBy { it }.findAll { _b, n -> n > 1 }
    duplicate_barcodes.each { barcode, n ->
        errors << "Barcode '${barcode}' is claimed by ${n} samplesheet rows; each barcode holds the reads of one library."
    }

    // -- Runs. Read from the header: a run column blank in every row is an error --
    def with_run = samples.count { it.meta.run }
    // Spreadsheets may add a byte-order mark or quotes
    def header = file(params.input).withReader { it.readLine() }.replace('\uFEFF', '')
    def has_run_column = 'run' in header.split(',')*.trim()*.replaceAll(/^"|"$/, '')
    if (has_run_column && with_run < samples.size()) {
        errors << "The 'run' column is filled in ${with_run} of ${samples.size()} samplesheet rows. Fill it in every row or drop the column."
    }

    // -- Read counts and quality floors --
    ['min_reads', 'subsample_reads', 'dorado_qscore_filter'].findAll { params[it] < 0 }.each {
        errors << "--${it} is ${params[it]}; it cannot be negative."
    }
    ['mmseqs2_min_identity', 'mmseqs2_min_coverage', 'mmseqs2_bitscore_margin', 'mmseqs2_species_margin'].findAll { params[it] < 0 || params[it] > 1 }.each {
        errors << "--${it} is ${params[it]}; it is a fraction between 0 and 1."
    }

    // -- Basecalling --
    def barcoded = samples.count { it.barcode }
    if (barcoded > 0 && barcoded < samples.size()) {
        errors << "The samplesheet mixes ${barcoded} barcode rows with ${samples.size() - barcoded} fastq rows. Basecalling reads one POD5 directory, so a run is either all barcodes or all fastq."
    }
    if (barcoded && with_run) {
        errors << "Barcode rows cannot carry a 'run': basecalling reads a single POD5 directory. Merge several runs by supplying their fastq instead."
    }
    if (barcoded && !params.dorado_pod5_dir) {
        errors << "The samplesheet gives barcodes, so the reads have to be basecalled. Say where the signal is with --dorado_pod5_dir."
    }
    if (!barcoded && params.dorado_pod5_dir) {
        errors << "--dorado_pod5_dir was given, but every samplesheet row names a fastq. There is nothing to basecall."
    }

    // -- Assignment plan against the catalog and the markers --
    plan.findAll { !it.gene }.each { row ->
        def known = params.reference_catalog[row.assigner]?.keySet()?.join(', ')
        errors << "Assignment '${row.assignment}' names preset '${row.preset}', which the catalog does not define for ${row.assigner}. Known presets: ${known ?: 'none'}."
    }
    plan.findAll { it.gene }.groupBy { it.assignment }.each { name, rows ->
        if (!rows.any { it.marker in used_markers }) {
            errors << "Assignment '${name}' targets the ${rows[0].gene} gene, which no marker in the samplesheet uses."
        }
    }
    plan.findAll { it.path && !it.path.exists() }.unique { it.assignment }.each { row ->
        errors << "Assignment '${row.assignment}' points at '${row.path}', which does not exist. A relative path is looked for next to the references sheet first, then in the launch directory."
    }
    def served = plan.findAll { it.gene }.collect { it.marker }.unique()
    def unserved = used_markers.intersect(markers.keySet()) - served
    if (unserved) {
        errors << "No assignment covers marker(s) ${unserved.join(', ')}. Add a plan row whose preset serves the gene they target."
    }

    // -- Metadata and the comparisons drawn from it --
    def factors = params.comparison_factors?.tokenize(',')*.trim()?.findAll()?.unique() ?: []
    if (factors && !params.metadata) {
        errors << "--comparison_factors was given without --metadata; there are no columns to compare by."
    }
    if (params.metadata && !metadata) {
        errors << "The metadata sheet ${params.metadata} has a header but no rows."
    }
    if (metadata) {
        def columns = metadata.first().keySet()
        if (!('sample' in columns)) {
            errors << "The metadata sheet has no 'sample' column."
        }
        def duplicate_samples = metadata.collect { it.sample }.countBy { it }.findAll { _s, n -> n > 1 }
        duplicate_samples.each { sample, n ->
            errors << "Sample '${sample}' has ${n} metadata rows. A specimen is described once, so that two markers cannot give it contradictory attributes."
        }
        def missing_factors = factors - columns
        if (missing_factors) {
            errors << "--comparison_factors names columns absent from the metadata sheet: ${missing_factors.join(', ')}. It has: ${columns.join(', ')}."
        }
        if (factors && !samples.collect { it.meta.sample }.intersect(metadata.collect { it.sample })) {
            errors << "No samplesheet sample has a metadata row, so there is nothing to compare by ${factors.join(', ')}. Check that both sheets spell the sample names the same way."
        }
    }
    if (factors.size() > 1 && !params.da_formula) {
        errors << "With ${factors.size()} comparison factors the differential-abundance model is ambiguous. Give one with --da_formula, e.g. '~ ${factors.join(' + ')}'."
    }
    if (params.da_formula && !factors) {
        errors << "--da_formula was given without --comparison_factors."
    }

    if (errors) {
        error("Input validation failed:\n" + errors.collect { "  - ${it}" }.join('\n'))
    }

    // -- Things worth saying but not worth failing over --
    if (metadata) {
        def described = metadata.collect { it.sample }
        def undescribed = samples.collect { it.meta.sample }.unique() - described
        if (undescribed) {
            log.warn("${undescribed.size()} sample(s) have no metadata row and will sit out the grouped analyses: ${undescribed.join(', ')}")
        }
        def unsequenced = described - samples.collect { it.meta.sample }.unique()
        if (unsequenced) {
            log.warn("${unsequenced.size()} metadata row(s) name samples absent from the samplesheet: ${unsequenced.join(', ')}")
        }
        if (!factors) {
            log.warn("Metadata was given without --comparison_factors: it will annotate the published tables, but no grouped analysis will run.")
        }
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    METHODS DESCRIPTION FOR MULTIQC
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    }
    else {
        meta["doi_text"] = ""
    }
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    def methods_text = mqc_methods_yaml.text

    def engine = new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
