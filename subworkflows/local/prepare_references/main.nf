include { ARIA2 as BLASTDB_METADATA                         } from '../../../modules/nf-core/aria2/main'
include { ARIA2 as TAXDUMP_DOWNLOAD                         } from '../../../modules/nf-core/aria2/main'
include { BLAST_BLASTDBCMD as BLASTDBCMD_EXTRACT_FASTA      } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { BLAST_BLASTDBCMD as BLASTDBCMD_EXTRACT_TAXMAPPING } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { BLAST_UPDATEBLASTDB                               } from '../../../modules/nf-core/blast/updateblastdb/main'
include { MMSEQS_CREATEDB                                   } from '../../../modules/nf-core/mmseqs/createdb/main'
include { MMSEQS_CREATETAXDB                                } from '../../../modules/nf-core/mmseqs/createtaxdb/main'
include { OSFCLIENT_FETCH                                   } from '../../../modules/nf-core/osfclient/fetch/main'
include { UNTAR as EMU_UNTAR                                } from '../../../modules/nf-core/untar/main'
include { UNTAR as TAXDUMP_UNTAR                            } from '../../../modules/nf-core/untar/main'

include { EXTRACT_LINEAGES                                  } from '../../../modules/local/extract_lineages/main'
include { INJECT_TAXON_GROUPS                               } from '../../../modules/local/inject_taxon_groups/main'
include { REFERENCE_MANIFEST                                } from '../../../modules/local/reference_manifest/main'

include { CHECK_REFERENCE_CACHE; schemeOf                    } from '../check_reference_cache'

workflow PREPARE_REFERENCES {
    take:
    ch_plan // channel: val(assignment)
    reference_cache // path: directory of previously built references, or null
    taxon_groups // path: the taxon group table

    main:
    def groups_md5 = taxon_groups.text.md5()

    // Several assignments can share a reference; it is built once
    def ch_wanted = ch_plan
        .map { row -> [referenceKey(row), row] }
        .groupTuple()
        .map { key, rows -> referenceMeta(key, rows.first()) }

    CHECK_REFERENCE_CACHE(ch_wanted, reference_cache, groups_md5)

    def ch_to_build = CHECK_REFERENCE_CACHE.out.missing
        .branch { meta ->
            emu: meta.assigner == 'emu'
            mmseqs_ncbi: meta.assigner == 'mmseqs2'
        }

    //
    // EMU: prebuilt databases
    //
    OSFCLIENT_FETCH(
        ch_to_build.emu.map { meta ->
            def (project, path) = osfSource(meta.source.first())
            [meta, project, path]
        }
    )
    EMU_UNTAR(OSFCLIENT_FETCH.out.download_files)

    //
    // MMseqs2: NCBI's 16S BLAST database plus the NCBI taxonomy
    //
    TAXDUMP_DOWNLOAD(ch_to_build.mmseqs_ncbi.map { meta -> [meta, sourceEnding(meta.source, 'taxdump.tar.gz')] })
    BLASTDB_METADATA(ch_to_build.mmseqs_ncbi.map { meta -> [meta, sourceEnding(meta.source, '-metadata.json')] })
    TAXDUMP_UNTAR(TAXDUMP_DOWNLOAD.out.downloaded_file)

    BLAST_UPDATEBLASTDB(ch_to_build.mmseqs_ncbi.map { meta -> [meta, meta.source.find { s -> s.startsWith('blastdb://') } - 'blastdb://'] })

    // Joined on meta.id before splitting, so two references never pair each other's parts
    def ch_blastdbcmd = ch_to_build.mmseqs_ncbi
        .map { meta -> [meta.id, meta] }
        .join(BLAST_UPDATEBLASTDB.out.db.map { meta, db -> [meta.id, db] })
        .multiMap { _id, meta, db ->
            entry: [meta, 'all', []]
            db: [meta, db]
        }

    BLASTDBCMD_EXTRACT_FASTA(ch_blastdbcmd.entry, ch_blastdbcmd.db, [])
    BLASTDBCMD_EXTRACT_TAXMAPPING(ch_blastdbcmd.entry, ch_blastdbcmd.db, [])

    // NCBI's only version is the last-updated date. A non-JSON file (stub, error page) means unknown.
    def ch_blastdb_version = BLASTDB_METADATA.out.downloaded_file.map { meta, metadata ->
        def text = metadata.text.trim()
        def recorded = text.startsWith('{')
            ? new groovy.json.JsonSlurper().parseText(text)['last-updated']
            : null
        [meta.id, recorded ? "last-updated ${recorded}" : 'no version published by NCBI']
    }

    // Groups are merged into the taxonomy before any tool reads it
    INJECT_TAXON_GROUPS(TAXDUMP_UNTAR.out.untar, taxon_groups)

    def ch_taxonomy = INJECT_TAXON_GROUPS.out.taxdump

    def ch_group_ids = INJECT_TAXON_GROUPS.out.group_ids
        .map { meta, json -> [meta.id, new groovy.json.JsonSlurper().parse(json)] }

    MMSEQS_CREATEDB(BLASTDBCMD_EXTRACT_FASTA.out.fasta)

    def ch_taxdb = MMSEQS_CREATEDB.out.db
        .map { meta, db -> [meta.id, meta, db] }
        .join(ch_taxonomy.map { meta, dump -> [meta.id, dump] })
        .join(BLASTDBCMD_EXTRACT_TAXMAPPING.out.text.map { meta, text -> [meta.id, text] })
        .multiMap { _id, meta, db, dump, mapping ->
            db: [meta, db]
            taxdump: [meta, dump]
            mapping: [meta, mapping]
        }

    MMSEQS_CREATETAXDB(ch_taxdb.db, ch_taxdb.taxdump, ch_taxdb.mapping)

    // Lineages of the taxa the reference can assign, which standardisation needs
    EXTRACT_LINEAGES(
        ch_taxonomy
            .map { meta, dump -> [meta.id, meta, dump] }
            .join(BLASTDBCMD_EXTRACT_TAXMAPPING.out.text.map { meta, text -> [meta.id, text] })
            .map { _id, meta, dump, mapping -> [meta, dump, mapping] }
    )

    //
    // Manifest for everything built
    //
    def ch_built_ncbi = MMSEQS_CREATETAXDB.out.db_with_taxonomy
        .map { meta, db -> [meta.id, meta, db] }
        .join(ch_blastdb_version)
        .join(ch_group_ids)
        .map { _id, meta, db, version, group_ids ->
            [meta + [group_ids: group_ids, scheme: schemeOf(meta)], db, version]
        }

    // Prebuilt databases carry no groups of ours
    def ch_built = ch_built_ncbi
        .mix(
            EMU_UNTAR.out.untar.map { meta, db -> [meta + [group_ids: [:]], db, 'unversioned upstream release'] },
        )

    // groups_md5 is added only here, so changing --taxon_groups does not rerun the downloads
    REFERENCE_MANIFEST(ch_built.map { meta, db, version -> [meta + [version: version, groups_md5: meta.groups ? groups_md5 : null], db, version] })

    def ch_lineages = EXTRACT_LINEAGES.out.lineages
        .map { meta, tsv -> [meta.key, tsv] }
        .mix(
            EMU_UNTAR.out.untar.map { meta, _db -> [meta.key, []] },
        )

    // Keyed on meta.key: two rows with one preset but different paths share an id
    def ch_references = REFERENCE_MANIFEST.out.reference
        .map { meta, db, manifest -> [meta.key, meta + [origin: 'built'], db, manifest] }
        .join(ch_lineages)
        .mix(CHECK_REFERENCE_CACHE.out.found)

    // Back to one entry per assignment
    def ch_per_assignment = ch_plan
        .map { row -> [referenceKey(row), row] }
        .combine(ch_references, by: 0)
        .map { _key, row, meta, db, manifest, lineages -> [row + [reference: meta], db, manifest, lineages] }

    emit:
    references = ch_per_assignment

    // Per reference: built, cached or given by path, and at which version
    provenance = ch_per_assignment.map { row, _db, _manifest, _lineages ->
        [
            row.assignment,
            row.reference.assigner,
            row.reference.preset,
            row.reference.scheme,
            row.reference.origin,
            row.reference.version ?: 'unknown',
        ].join('\t') + '\n'
    }
    // Only what this run built; cached and given references already live where the user chose
    published  = ch_references
        .filter { _key, meta, _db, _manifest, _lineages -> meta.origin == 'built' }
        .map { _key, meta, db, manifest, lineages -> [meta, [db, manifest, lineages]] }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PLAN ROWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// A path given in the sheet makes that row's reference its own, even if the preset matches another
def referenceKey(row) {
    return [row.assigner, row.preset, row.path ?: 'resolved'].join('|')
}

def referenceMeta(key, row) {
    return [
        id: "${row.assigner}_${row.preset}".toString(),
        key: key,
        assigner: row.assigner,
        preset: row.preset,
        gene: row.gene,
        scheme: row.scheme,
        ladder: row.ladder,
        source: row.source,
        groups: row.groups,
        path: row.path,
    ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SOURCES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// osf://<project>/<path within the project>
def osfSource(source) {
    def rest = source - 'osf://'
    return [rest.tokenize('/').first(), rest.substring(rest.indexOf('/') + 1)]
}

def sourceEnding(sources, suffix) {
    return sources.find { s -> s.endsWith(suffix) }
}
