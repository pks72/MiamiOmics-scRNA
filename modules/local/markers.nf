process MARKERS {
    label 'process_medium'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/markers", mode: params.publish_dir_mode, pattern: '*.{tsv,tsv.gz,png}'

    input:
    path rds

    output:
    path 'markers_all.tsv.gz', emit: all
    path 'markers_top.tsv',    emit: top
    path '*.png',              emit: plots, optional: true
    path 'versions.yml',       emit: versions

    script:
    """
    find_markers.R --input ${rds} --seed ${params.seed} --process_name ${task.process}
    """

    stub:
    """
    echo cluster | gzip > markers_all.tsv.gz
    printf 'cluster\\tgene\\n' > markers_top.tsv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
