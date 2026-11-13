process COMPOSITION {
    label 'process_single'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/composition", mode: params.publish_dir_mode, pattern: '*.{tsv,png}'

    input:
    path rds
    path contrasts

    output:
    path 'composition_*.tsv', emit: tables
    path '*.png',             emit: plots
    path 'versions.yml',      emit: versions

    script:
    def ct = contrasts ? "--contrasts ${contrasts}" : ''
    """
    composition.R --input ${rds} ${ct} --process_name ${task.process}
    """

    stub:
    """
    printf 'sample\\tcelltype\\tn_cells\\tproportion\\n' > composition_long.tsv
    touch composition_barplot.png
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
