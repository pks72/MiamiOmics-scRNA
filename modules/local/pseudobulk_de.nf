process PSEUDOBULK_DE {
    tag "${params.de_method}"
    label 'process_medium'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/pseudobulk_de", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path rds
    path contrasts

    output:
    path 'de_summary.tsv',            emit: summary
    path 'pseudobulk_samples.tsv',    emit: samples
    path 'pseudobulk_counts.tsv.gz',  emit: counts
    path 'de',                        emit: de
    path 'ipa',                       emit: ipa
    path 'gsea',                      emit: gsea
    path '*.png',                     emit: plots, optional: true
    path 'versions.yml',              emit: versions

    script:
    """
    pseudobulk_de.R --input ${rds} --contrasts ${contrasts} --method ${params.de_method} \\
        --min_cells ${params.pb_min_cells} --min_reps ${params.pb_min_reps} --fdr ${params.de_fdr} --lfc ${params.de_lfc} \\
        --process_name ${task.process}
    """

    stub:
    """
    mkdir -p de ipa gsea
    printf 'contrast_id\\tcelltype\\tstatus\\n' > de_summary.tsv
    printf 'pseudobulk\\tcelltype\\tsample\\tn_cells\\n' > pseudobulk_samples.tsv
    echo gene | gzip > pseudobulk_counts.tsv.gz
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
