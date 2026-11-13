process EXPORT {
    label 'process_low'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/objects", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path rds

    output:
    path "${params.output_prefix}.seurat.rds", emit: seurat
    path 'anndata_export',                     emit: anndata
    path "${params.output_prefix}.h5ad",       emit: h5ad, optional: true
    path 'export_summary.tsv',                 emit: summary
    path 'versions.yml',                       emit: versions

    script:
    """
    export_anndata.R --input ${rds} --prefix ${params.output_prefix} --h5ad ${params.export_h5ad} \\
        --process_name ${task.process}
    """

    stub:
    """
    touch ${params.output_prefix}.seurat.rds
    mkdir -p anndata_export
    printf 'n_cells\\th5ad\\n0\\tstub\\n' > export_summary.tsv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
