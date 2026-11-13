process AMBIENT_SOUPX {
    tag "${sample}"
    label 'process_low'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/qc/ambient", mode: params.publish_dir_mode, pattern: '*.tsv'

    input:
    tuple val(sample), path(rds), path(raw, stageAs: 'raw/*')

    output:
    tuple val(sample), path("${sample}.soupx.rds"), emit: rds
    path "${sample}.soupx_stats.tsv",               emit: stats
    path 'versions.yml',                            emit: versions

    script:
    """
    ambient_soupx.R --sample ${sample} --input ${rds} --raw ${raw} \\
        --contamination ${params.soupx_contamination} --seed ${params.seed} --process_name ${task.process}
    """

    stub:
    """
    touch ${sample}.soupx.rds
    printf 'sample\\tstatus\\n${sample}\\tstub\\n' > ${sample}.soupx_stats.tsv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
