process SAMPLESHEET_CHECK {
    tag "${samplesheet.name}"
    label 'process_single'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/pipeline_info", mode: params.publish_dir_mode, saveAs: { fn -> fn == 'versions.yml' ? null : fn }

    input:
    path samplesheet
    path contrasts

    output:
    path 'samplesheet.valid.csv', emit: csv
    path 'versions.yml',          emit: versions

    script:
    def ct = contrasts ? "--contrasts ${contrasts}" : ''
    """
    check_samplesheet.R --samplesheet ${samplesheet} ${ct} --batch_key ${params.batch_key} \\
        --output samplesheet.valid.csv --process_name ${task.process}
    """

    stub:
    """
    cp ${samplesheet} samplesheet.valid.csv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
