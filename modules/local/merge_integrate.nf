process MERGE_INTEGRATE {
    tag "${params.normalization}/${params.integration}"
    label 'process_medium'
    container "ghcr.io/pks72/miamiomics-scrna:0.9.0"
    conda "${moduleDir}/../../containers/environment.yml"
    publishDir "${params.outdir}/integration", mode: params.publish_dir_mode, pattern: '*.{tsv,png}'

    input:
    path rds_files, stageAs: 'samples/*'
    path samplesheet

    output:
    path 'merged.rds',                     emit: rds
    path 'merge_summary.tsv',              emit: summary
    path 'integration_batch_mixing.tsv',   emit: mixing
    path '*.png',                          emit: plots
    path 'versions.yml',                   emit: versions

    script:
    def inputs = rds_files instanceof List ? rds_files.join(',') : rds_files.toString()
    """
    merge_integrate.R --inputs ${inputs} --samplesheet ${samplesheet} --species ${params.species} \\
        --normalization ${params.normalization} --n_hvg ${params.n_hvg} --n_pcs ${params.n_pcs} \\
        --integration ${params.integration} --batch_key ${params.batch_key} \\
        --min_cells_per_gene ${params.min_cells_per_gene} --seed ${params.seed} --process_name ${task.process}
    """

    stub:
    """
    touch merged.rds pca_elbow.png
    printf 'n_cells\\n0\\n' > merge_summary.tsv
    printf 'reduction\\tmean_batch_entropy\\n' > integration_batch_mixing.tsv
    printf '"%s":\\n    r-base: "stub"\\n' "${task.process}" > versions.yml
    """
}
