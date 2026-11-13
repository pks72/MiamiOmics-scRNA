process LOAD_SAMPLE {
    tag "${sample}"
    label 'process_low'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/qc/load", mode: params.publish_dir_mode, pattern: '*.tsv'

    input:
    tuple val(sample), path(matrix, stageAs: 'input/*'), path(barcodes), val(format)

    output:
    tuple val(sample), path("${sample}.loaded.rds"), emit: rds
    path "${sample}.load_stats.tsv",                 emit: stats
    path 'versions.yml',                             emit: versions

    script:
    def bc = barcodes ? "--barcodes ${barcodes}" : ''
    """
    load_sample.R --sample ${sample} --input ${matrix} --format ${format ?: 'auto'} ${bc} \\
        --process_name ${task.process}
    """

    stub:
    """
    touch ${sample}.loaded.rds
    printf 'sample\\tn_cells_loaded\\n${sample}\\t0\\n' > ${sample}.load_stats.tsv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
