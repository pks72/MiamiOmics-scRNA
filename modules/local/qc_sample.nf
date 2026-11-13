process QC_SAMPLE {
    tag "${sample}"
    label 'process_low'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/qc/cells", mode: params.publish_dir_mode, pattern: '*.{tsv,tsv.gz,png}'

    input:
    tuple val(sample), path(rds)
    path mito_genes
    path ribo_genes

    output:
    tuple val(sample), path("${sample}.qc.rds"), emit: rds
    path "${sample}.qc_funnel.tsv",              emit: funnel
    path "${sample}.qc_thresholds.tsv",          emit: thresholds
    path "${sample}.qc_cells.tsv.gz",            emit: cells
    path "${sample}.qc_*.png",                   emit: plots
    path 'versions.yml',                         emit: versions

    script:
    def mt   = mito_genes ? "--mito_genes ${mito_genes}" : ''
    def rb   = ribo_genes ? "--ribo_genes ${ribo_genes}" : ''
    def mmax = params.qc_mito_max != null ? "--mito_max ${params.qc_mito_max}" : ''
    def rmax = params.qc_ribo_max != null ? "--ribo_max ${params.qc_ribo_max}" : ''
    def hmax = params.qc_hb_max   != null ? "--hb_max ${params.qc_hb_max}" : ''
    """
    qc_sample.R --sample ${sample} --input ${rds} --species ${params.species} --assay_type ${params.assay_type} \\
        ${mt} ${rb} --nmads ${params.qc_nmads} --mito_nmads ${params.qc_mito_nmads} ${mmax} ${rmax} ${hmax} \\
        --min_features ${params.qc_min_features} --min_counts ${params.qc_min_counts} \\
        --filter ${params.qc_filter} --process_name ${task.process}
    """

    stub:
    """
    touch ${sample}.qc.rds ${sample}.qc_violin.png
    printf 'sample\\tstep\\tn_before\\tn_removed\\tn_after\\trule\\n' > ${sample}.qc_funnel.tsv
    printf 'sample\\tmetric\\tlower\\tupper\\trule\\n' > ${sample}.qc_thresholds.tsv
    echo cell | gzip > ${sample}.qc_cells.tsv.gz
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
