include { UNTAR as REFERENCE_UNTAR } from '../../../modules/nf-core/untar/main'

// Looks up each wanted reference: a path in the sheet first, then --reference_cache
workflow CHECK_REFERENCE_CACHE {
    take:
    ch_wanted       // channel: val(reference meta)
    reference_cache // path: directory of previously built references, or null
    groups_md5      // string: md5 of the taxon group table

    main:
    // A packed reference in the sheet (as remote test data must be) is unpacked before it is read
    def ch_wanted_by_form = ch_wanted.branch { meta ->
        packed: meta.path?.name?.endsWith('.tar.gz')
        unpacked: true
    }
    REFERENCE_UNTAR(ch_wanted_by_form.packed.map { meta -> [meta, meta.path] })

    def ch_checked = ch_wanted_by_form.unpacked
        .map { meta -> [meta, resolveReference(meta, reference_cache, groups_md5)] }
        .branch { _meta, existing ->
            found: existing
            missing: true
        }

    emit:
    found   = ch_checked.found.map { _meta, existing -> existing }  // channel: [ key, meta, db, manifest, lineages ]
        .mix(REFERENCE_UNTAR.out.untar.map { meta, dir -> describeExisting(meta, dir, 'path') })
    missing = ch_checked.missing.map { meta, _existing -> meta }   // channel: val(reference meta)
}

// Returns the reference, or null when it has to be built; a cache hit is never refreshed
def resolveReference(meta, reference_cache, groups_md5) {
    if (meta.path) {
        return describeExisting(meta, meta.path, 'path')
    }
    def entry = reference_cache ? file("${reference_cache}/${meta.assigner}/${meta.preset}") : null
    if (!entry?.exists()) {
        return null
    }
    // describeExisting fails on a broken or mismatched entry
    def existing = describeExisting(meta, entry, 'cache')
    def recorded = existing[1]
    if (recorded.pipeline_version != workflow.manifest.version) {
        log.warn("The cached ${meta.id} was built by nanotax ${recorded.pipeline_version}, not ${workflow.manifest.version}; it is rebuilt rather than reused.")
        return null
    }
    if (meta.groups && recorded.groups_md5 != groups_md5) {
        log.warn("The cached ${meta.id} was built with a different --taxon_groups table; it is rebuilt rather than reused.")
        return null
    }
    return existing
}

// A cache entry without a manifest is an error; a path without one is a database of unknown version
def describeExisting(meta, path, origin) {
    def manifest = file("${path}/manifest.json")
    if (!manifest.exists()) {
        if (origin == 'cache') {
            error("The cached reference at ${path} has no manifest.json. Nothing can say what it is, so it is not safe to use; delete the entry and let it rebuild.")
        }
        return [meta.key, meta + [origin: origin, version: 'unknown'], path, [], lineagesBeside(path)]
    }
    def recorded = new groovy.json.JsonSlurper().parse(manifest)
    if (origin == 'cache') {
        checkCacheEntry(meta, path, recorded)
    }
    def db = recorded.db_dir ? file("${path}/${recorded.db_dir}") : path
    def described = [
        origin: origin,
        version: recorded.version ?: 'unknown',
        pipeline_version: recorded.pipeline_version,
        groups_md5: recorded.taxon_groups_md5,
        scheme: recorded.scheme ?: schemeOf(meta),
    ]
    return [meta.key, meta + described, db, manifest, lineagesBeside(path)]
}

def lineagesBeside(path) {
    def lineages = file("${path}/lineages.tsv")
    return lineages.exists() ? lineages : []
}

// Refuses a cache entry that holds something other than its slot says
def checkCacheEntry(meta, path, recorded) {
    ['assigner', 'preset', 'gene', 'ladder'].each { field ->
        if (recorded[field] && recorded[field] != meta[field]) {
            error("The cached reference at ${path} says its ${field} is '${recorded[field]}', but it sits where ${meta[field]} belongs. The cache is not laid out the way it is read.")
        }
    }
    if (recorded.scheme && recorded.scheme != schemeOf(meta)) {
        error("The cached reference at ${path} was built against the '${recorded.scheme}' taxonomy, and ${meta.preset} needs '${schemeOf(meta)}'. Identifiers from the two do not denote the same taxa; delete the entry and let it rebuild.")
    }
    if (recorded.db_dir && !file("${path}/${recorded.db_dir}").exists()) {
        error("The cached reference at ${path} names '${recorded.db_dir}' as its database, and there is nothing there.")
    }
}

// Merged groups make a different taxonomy, so a different scheme
def schemeOf(meta) {
    return meta.groups ? "${meta.scheme}+groups" : meta.scheme
}
