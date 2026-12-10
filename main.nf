#!/usr/bin/env nextflow
// Copyright (C) 2024 Genome Research Ltd.

/*
========================================================================================
    HELP
========================================================================================
*/

// def logo = nextflowtool.NextflowTool.logo(workflow, params.monochrome_logs)

// log.info logo

// nextflowtool.NextflowTool.commandLineParams(workflow.commandLine, log, params.monochrome_logs)


def printHelp() {
    nextflowtool.NextflowTool.help_message("${workflow.ProjectDir}/schema.json", 
                               [],
    params.monochrome_logs, log)
}


// if a Bakta DB doesn't exist, this value will be null
def parsed_bakta_db_type = utils.PannotatorUtils.get_bakta_db_type("${params.bakta_db}")
// if the DB doesn't exist, it will be downloaded using provided type
def bakta_db_type = parsed_bakta_db_type ? parsed_bakta_db_type : params.bakta_db_type 

/*
========================================================================================
    IMPORT MODULES/SUBWORKFLOWS
========================================================================================
*/
include { DIR_PARSE; 
          MANIFEST_PARSE                                    } from './subworkflows/parse_input.nf'
include { BATCHER                                           } from './subworkflows/helpers.nf'
include { FIND_CDSS                                         } from './subworkflows/find_cdss.nf'
include { ANNOTATE_PROTEINS; 
          ANNOTATE_WITH_AUX_DB                              } from './subworkflows/annotate_proteins.nf'
include { CLUSTER_PROTEOME                                  } from './subworkflows/proteome_clustering.nf'
include { MERGE_ANNOTATIONS                                 } from './modules/merge_annotations.nf'
include { DETECT_PSEUDOGENES_OPTIONAL as DETECT_PSEUDOGENES } from './subworkflows/detect_pseudogenes.nf'
include { FIND_RNAS                                         } from './modules/find_rnas.nf'
include { DOWNLOAD_BAKTA_DB                                 } from './modules/helpers.nf'
include { SORF_EXTRA                                        } from './modules/find_sorf_extra.nf'
include { EXTEND_OR_GENERATE_AUXILIARY_DB                   } from './modules/generate_auxiliary_db.nf'
include { EXTEND_ANNOTATIONS                                } from './modules/extend_annotations.nf'
include { BAKPACK_REDUCE                                    } from './modules/bakpack.nf'



/*
========================================================================================
    RUN MAIN WORKFLOW
========================================================================================
*/

workflow {
    if (params.help) {
        printHelp()
        exit 0
    }

    // TODO: even wich `cache` directive set to false
    // the database is stored twice - in the workdir and publishdir
    // use the bakta_db config parameter as input for subsequent processes
    // instead of the output of the DOWNLOAD_BAKTA_DB process
    // and set publishDir move to `move` in that process
    if ( file(params.bakta_db).exists() ) {
        bakta_db = channel.value(file(params.bakta_db))
    } else {
        println "Downloading bakta db to ${params.bakta_db}"
        bakta_db = DOWNLOAD_BAKTA_DB(params.bakta_db_type).first() // forces a value channel
    }

    // Validate input as either manifest or a directory
    if ( !params.manifest && !params.indir ) {
        error "ERROR: Problem with input -> User must supply either --maniest <manifest.csv> or --indir <path/to/dir> parameters, neither was given"
    }
    if ( params.manifest && params.indir ) { 
        error "ERROR: Problem with input -> User must supply either --maniest <manifest.csv> or --indir <path/to/dir> parameters, both were given"
    }
    if ( params.manifest ) { 
        infiles = MANIFEST_PARSE(params.manifest)
    } else if ( params.indir ) {
        infiles = DIR_PARSE(params.indir)
    }

    // Validate Bakpack options
    valid_bakpack_reduce_formats = ["zipped", "json"]
    if ( params.bakpack_reduce_outfmt !in valid_bakpack_reduce_formats ) {
        error "ERROR: --bakpack_outfmt must be one of ${valid_bakpack_reduce_formats.join(', ')}, got '${valid_bakpack_reduce_formats}'"
    }

    // Load assemblies into batches and track this metadata
    batches_and_bakta_db = BATCHER(infiles, bakta_db, params.batch_size)

    //-----------------------------
    // CDS prediction
    //-----------------------------
    cds_outputs = FIND_CDSS(batches_and_bakta_db)
    batch_cds_faas = cds_outputs.map { meta, faa, pkl -> faa } // no meta as all inputs pool in CLUSTER_PROTEOME
    batch_cds_pkls = cds_outputs.map { meta, faa, pkl -> tuple(meta, pkl) }

    //-----------------------------
    // Cluster + annotate
    //-----------------------------
    CLUSTER_PROTEOME(batch_cds_faas)
    CLUSTER_PROTEOME.out.set { cluster_out_ch }  

    // TODO: use multiMap (https://docs.seqera.io/nextflow/reference/operator#multimap)
    rep_proteins_ch = cluster_out_ch.map { all_seqs, clustering_tsv, rep_seq -> rep_seq }
    clustering_tsv_ch = cluster_out_ch.map { all_seqs, clustering_tsv, rep_seq -> clustering_tsv }
    all_seqs_ch = cluster_out_ch.map { all_seqs, clustering_tsv, rep_seq -> all_seqs }   

    rep_proteins_ch
        .combine(bakta_db)
        .set { rep_proteins_and_dbs }

    hmm_ch = params.user_hmms ? Channel.of(file(params.user_hmms)) : []
    prots_ch = params.user_proteins ? Channel.of(file(params.user_proteins)) : []

    // if an auxiliary db path is provided, utilise it
    // to propagate existing annotations into the annotation JSON
    if ( params.auxiliary_db && file(params.auxiliary_db).exists() ) {

        auxiliary_db = Channel.of(file(params.auxiliary_db))

        rep_proteins_and_dbs
            .combine(auxiliary_db)
            .set { rep_proteins_and_dbs }

        ANNOTATE_WITH_AUX_DB(rep_proteins_and_dbs, hmm_ch, prots_ch)
        ANNOTATE_WITH_AUX_DB.out.bulk_annotations
            .set { bulk_annotations }
    } else {
        ANNOTATE_PROTEINS(rep_proteins_and_dbs, hmm_ch, prots_ch)
        ANNOTATE_PROTEINS.out.bulk_annotations
            .set { bulk_annotations }
    }

    //-----------------------------
    // Extend annotations to cluster members
    // (for non-identical clustering)
    //-----------------------------

    if( params.mmseqs_clustering != "strict" ) {
        log.info "Extending annotations to cluster members (non-identical clustering)"
        EXTEND_ANNOTATIONS(
            clustering_tsv_ch,
            all_seqs_ch,
            bulk_annotations
        )
        bulk_ann_final_ch = EXTEND_ANNOTATIONS.out.bulk_annotations_extended.first() // forces a value channel
    } else {
        bulk_ann_final_ch = bulk_annotations.first() // forces a value channel
    }

    //-----------------------------
    // Merge annotations
    //-----------------------------
    
    // NOTE: cache is not utilised if channel values are collected in a different order
    // TODO: sort collected values in cds_pkl_list_ch?
    batch_annotated_pickles = MERGE_ANNOTATIONS(batch_cds_pkls, bulk_ann_final_ch)

    if ( params.bakta_db_type == 'full' ) {
        ch_cds_annot_pkl = DETECT_PSEUDOGENES(batch_annotated_pickles, bakta_db)
    } else {
        ch_cds_annot_pkl = batch_annotated_pickles
    }

    //-----------------------------
    // RNA prediction
    //-----------------------------
    batch_rna_pkls = FIND_RNAS(batches_and_bakta_db)
    
    //-----------------------------
    // SORF extra search
    //-----------------------------
    ch_cds_keyed = ch_cds_annot_pkl.map { metacds, picklecds -> tuple(metacds.tag, metacds, picklecds)  }
    ch_rna_keyed = batch_rna_pkls.map { metarna, picklerna -> tuple(metarna.tag, picklerna) }
    ch_asm_keyed = batches_and_bakta_db.map { metaass, assemblies, bakta_db -> tuple(metaass.tag, assemblies, bakta_db) }

    ch_sorf_in = ch_cds_keyed
        .join(ch_rna_keyed)
        .join(ch_asm_keyed)
        .map { batchtag, cds_meta, cds_pkl, rna_pkl, asm, bakta_db -> tuple(cds_meta, asm, cds_pkl, rna_pkl, bakta_db) }

    SORF_EXTRA(ch_sorf_in)

    if (params.bundle_annotations) {
        BAKPACK_REDUCE(SORF_EXTRA.out.tar_archives_for_bakpack)
    }


    // TODO: refactor branching
    if ( params.auxiliary_db && (!file(params.auxiliary_db).exists() || params.extend_auxdb) ) {
        SORF_EXTRA.out.pkl_annotations
            .collect()
            .set { final_pkl_anno }

        ch_cds_annot_pkl
            .collect()
            .set { all_cds_annot_pkl }

        auxiliary_db = Channel.of(file(params.auxiliary_db))

        EXTEND_OR_GENERATE_AUXILIARY_DB(final_pkl_anno, all_cds_annot_pkl, auxiliary_db, bulk_annotations)
    }
}
