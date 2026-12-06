#!/usr/bin/env nextflow
// Test harness: runs the input-parsing and batching subworkflows in isolation
// (no Bakta, no containers) and prints their outputs as JSON lines prefixed with
// a marker so tests/workflow/test_input_batching.py can parse them.

// params must be declared before the includes so the modules see them
params.indir            = null
params.manifest         = null
params.infile_extension = ""
params.batch_size       = 2
params.bakta_db         = null

include { DIR_PARSE; MANIFEST_PARSE } from '../../../subworkflows/parse_input.nf'
include { BATCHER                   } from '../../../subworkflows/helpers.nf'

workflow {
    infiles = params.manifest ? MANIFEST_PARSE(params.manifest) : DIR_PARSE(params.indir)

    infiles.map { meta, asm ->
        "@@INFILE " + groovy.json.JsonOutput.toJson([id: meta.id, path: meta.path, file: asm.toString()])
    }.view()

    BATCHER(infiles, channel.value(file(params.bakta_db)), params.batch_size)
        .map { meta, asms, db ->
            "@@BATCH " + groovy.json.JsonOutput.toJson([
                batch_id : meta.batch_id,
                tag      : meta.tag,
                asm_ids  : meta.asm_ids,
                asm_paths: meta.asm_paths,
                files    : asms.collect { it.name },
                db       : db.toString(),
            ])
        }
        .view()
}
