process STANDARDISE_EMU {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/55/556de274e44ba4d47ff903259494c0694133c9da844ff59ff13b1b3ea6cce267/data'
        : 'community.wave.seqera.io/library/python:3.14--b68ef4fd08d59ba1'}"

    input:
    tuple val(meta), path(reports, stageAs: 'reports/*'), path(manifest), path(db)
    path depths
    path metadata

    output:
    tuple val(meta), path("${meta.assignment}"), emit: assignment
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    def metadata_arg = metadata ? "--metadata ${metadata}" : ''
    def manifest_arg = manifest ? "--manifest ${manifest}" : ''
    // The database's own taxonomy, so ranks it has entries for keep its identifiers
    def taxonomy_arg = db ? "--taxonomy ${db}/taxonomy.tsv" : ''
    """
    standardise_emu.py \\
        --reports reports/* \\
        --depths ${depths} \\
        ${manifest_arg} \\
        ${taxonomy_arg} \\
        ${metadata_arg} \\
        --ladder '${meta.ladder.join(',')}' \\
        --assignment '${meta.assignment}' \\
        --marker '${meta.marker}' \\
        --gene '${meta.gene}' \\
        --scheme '${meta.scheme}' \\
        --pipeline-version '${workflow.manifest.version}' \\
        --outdir '${meta.assignment}'
    """

    stub:
    """
    mkdir -p '${meta.assignment}'
    cd '${meta.assignment}'
    printf 'feature_id\\nunassigned\\n' > abundance.tsv
    printf 'feature_id\\trank_index\\trank\\ttaxon_id\\ttaxon\\n' > taxonomy.tsv
    printf 'rank_index\\trank\\n' > coverage.tsv
    printf 'sample\\n' > samples.tsv
    echo '{}' > assignment.json
    """
}
