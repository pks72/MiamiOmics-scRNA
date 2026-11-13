process DOUBLETS {
    tag "${sample}"
    label 'process_low'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/qc/doublets", mode: params.publish_dir_mode, pattern: '*.{tsv,tsv.gz}'

    input:
    tuple val(sample), path(rds)

    output:
    tuple val(sample), path("${sample}.doublets.rds"), emit: rds
    path "${sample}.doublet_funnel.tsv",               emit: funnel
    path "${sample}.doublets.tsv.gz",                  emit: calls
    path 'versions.yml',                               emit: versions

    script:
    """
    doublets.R --sample ${sample} --input ${rds} --method ${params.doublet_method} \\
        --remove ${params.doublet_remove} --seed ${params.seed} --process_name ${task.process}
    """

    stub:
    """
    touch ${sample}.doublets.rds
    printf 'sample\\tstep\\tn_before\\tn_removed\\tn_after\\trule\\n' > ${sample}.doublet_funnel.tsv
    echo cell | gzip > ${sample}.doublets.tsv.gz
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
