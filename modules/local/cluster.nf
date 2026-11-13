process CLUSTER {
    tag "res ${params.cluster_resolution}"
    label 'process_medium'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/clustering", mode: params.publish_dir_mode, pattern: '*.{tsv,png}'

    input:
    path rds

    output:
    path 'clustered.rds',                    emit: rds
    path 'cluster_resolution_summary.tsv',   emit: summary
    path 'cluster_sizes_by_sample.tsv',      emit: sizes
    path '*.png',                            emit: plots
    path 'versions.yml',                     emit: versions

    script:
    """
    cluster.R --input ${rds} --resolutions ${params.cluster_resolutions} --resolution ${params.cluster_resolution} \\
        --stability_iter ${params.cluster_stability_iter} --seed ${params.seed} --process_name ${task.process}
    """

    stub:
    """
    touch clustered.rds umap_clusters.png
    printf 'resolution\\tn_clusters\\n' > cluster_resolution_summary.tsv
    printf 'cluster\\tsample\\tFreq\\n' > cluster_sizes_by_sample.tsv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
