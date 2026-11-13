process REPORT {
    label 'process_single'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : (fn == 'cell_funnel.tsv' ? "qc/${fn}" : fn) }

    input:
    path report_files, stageAs: 'inputs/*'
    path params_json
    path software_versions

    output:
    path 'miamiomics_scrna_report.html', emit: html
    path 'cell_funnel.tsv',              emit: funnel, optional: true
    path 'versions.yml',                 emit: versions

    script:
    """
    make_report.R --input_dir inputs --params ${params_json} --software_versions ${software_versions} \\
        --pipeline_version ${workflow.manifest.version} --process_name ${task.process}
    """

    stub:
    """
    echo '<html></html>' > miamiomics_scrna_report.html
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
