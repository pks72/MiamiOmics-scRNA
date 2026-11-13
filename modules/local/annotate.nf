process ANNOTATE {
    label 'process_medium'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/annotation", mode: params.publish_dir_mode, pattern: '*.{tsv,tsv.gz,png}'

    input:
    path rds
    val  reference_name     // 'celldex::<Dataset>' or ''
    path reference_file, stageAs: 'reference/*'
    path marker_sets

    output:
    path 'annotated.rds',          emit: rds
    path 'cluster_annotation.tsv', emit: clusters
    path 'cell_annotation.tsv.gz', emit: cells
    path '{umap_*.png,module_scores_heatmap.png,marker_set_genes_found.tsv,singler_cell_labels.tsv.gz}', emit: extra, optional: true
    path 'versions.yml',           emit: versions

    script:
    def ref = reference_name ? "--reference ${reference_name}" : (reference_file ? "--reference ${reference_file}" : '')
    def ms  = marker_sets ? "--marker_sets ${marker_sets}" : ''
    def ctc = params.celltype_column ? "--celltype_column ${params.celltype_column}" : ''
    """
    annotate.R --input ${rds} ${ref} --reference_label ${params.singler_label_column} ${ms} \\
        --label_source ${params.annotation_label_source} ${ctc} --seed ${params.seed} --process_name ${task.process}
    """

    stub:
    """
    touch annotated.rds
    printf 'cluster\\tcelltype\\n' > cluster_annotation.tsv
    echo cell | gzip > cell_annotation.tsv.gz
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
