process FIND_RNAS {
    tag { meta.tag }
    label "rnas_search"
    label 'bakta'
    publishDir "${params.outdir}/predicted_rnas", enabled: params.save_intermediate, mode: 'copy'

    input:
    tuple val(meta), path(assemblies), path(bakta_db)

    output:
    tuple val(meta), path("${meta.tag}.rna-only.pkl")

    script:
    def individual_pickles = meta.asm_ids.collect { asm_id -> "RNAs_bakta/${asm_id}.rna-only.pkl" }.join(' ')
    def rm_RNAs_bakta = params.save_intermediate ? "" : "rm -rf RNAs_bakta/"
    """
    export TMPDIR=\$(mktemp -d)
    echo \$TMPDIR

    cleanup() {
        echo "Cleaning up \$TMPDIR..."
        rm -rf "\$TMPDIR"
    }
    trap cleanup EXIT

    # Run bakta on each assembly of the batch, named by its sample ID
    ${utils.PannotatorUtils.sampleArrays(meta.asm_ids, assemblies)}
    for i in "\${!sample_ids[@]}"; do
        id="\${sample_ids[\$i]}"
        asm="\${asm_files[\$i]}"
        bakta --db ${bakta_db} --rna-only  \
          --output RNAs_bakta  \
          --prefix "\$id" \
          --force \
          --threads ${task.cpus} \
        "\$asm"
    done

    # Concatenate to batch-level files
    manage_pkls.py batch \\
        --sample-ids ${meta.asm_ids.join(',')} \\
        --output ${meta.tag}.rna-only.pkl \\
        ${individual_pickles}
    # clean up individual files if save_intermediate == false
    ${rm_RNAs_bakta}
    """
}
