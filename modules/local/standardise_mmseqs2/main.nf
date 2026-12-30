process STANDARDISE_MMSEQS2 {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/55/556de274e44ba4d47ff903259494c0694133c9da844ff59ff13b1b3ea6cce267/data'
        : 'community.wave.seqera.io/library/python:3.14--b68ef4fd08d59ba1'}"

    input:
    tuple val(meta), path(hits, stageAs: 'hits/*'), path(lineages), path(manifest)
    path depths
    path metadata
    val min_identity
    val bitscore_margin
    val species_margin

    output:
    tuple val(meta), path("${meta.assignment}"), emit: assignment
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    def metadata_arg = metadata ? "--metadata ${metadata}" : ''
    // A reference handed over by path may carry no manifest
    def manifest_arg = manifest ? "--manifest ${manifest} --taxon-groups ${manifest}" : ''
    """
    standardise_mmseqs2.py \\
        --hits hits/* \\
        --lineages ${lineages} \\
        --depths ${depths} \\
        ${manifest_arg} \\
        ${metadata_arg} \\
        --ladder '${meta.ladder.join(',')}' \\
        --assignment '${meta.assignment}' \\
        --marker '${meta.marker}' \\
        --gene '${meta.gene}' \\
        --scheme '${meta.scheme}' \\
        --pipeline-version '${workflow.manifest.version}' \\
        --min-identity ${min_identity} \\
        --bitscore-margin ${bitscore_margin} \\
        --species-margin ${species_margin} \\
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
