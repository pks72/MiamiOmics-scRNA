#!/usr/bin/env nextflow
/*
========================================================================================
    MiamiOmics-scRNA
    Downstream single-cell / single-nucleus RNA-seq analysis from count matrices (R/Seurat)
    https://github.com/pks72/MiamiOmics-scRNA
----------------------------------------------------------------------------------------
    samplesheet -> load -> [SoupX] -> MAD-based QC -> doublets -> merge / normalise /
    HVG / PCA / integration -> multi-resolution clustering + UMAP -> markers ->
    [SingleR / marker-set annotation] -> pseudobulk DE (+ IPA / GSEA exports) ->
    composition -> Seurat .rds + AnnData-compatible export -> HTML report
========================================================================================
*/
nextflow.enable.dsl = 2

include { SAMPLESHEET_CHECK } from './modules/local/samplesheet_check'
include { LOAD_SAMPLE       } from './modules/local/load_sample'
include { AMBIENT_SOUPX     } from './modules/local/ambient_soupx'
include { QC_SAMPLE         } from './modules/local/qc_sample'
include { DOUBLETS          } from './modules/local/doublets'
include { MERGE_INTEGRATE   } from './modules/local/merge_integrate'
include { CLUSTER           } from './modules/local/cluster'
include { MARKERS           } from './modules/local/markers'
include { ANNOTATE          } from './modules/local/annotate'
include { PSEUDOBULK_DE     } from './modules/local/pseudobulk_de'
include { COMPOSITION       } from './modules/local/composition'
include { EXPORT            } from './modules/local/export'
include { REPORT            } from './modules/local/report'

def helpMessage() {
    log.info """
    MiamiOmics-scRNA v${workflow.manifest.version}

    Usage:
      nextflow run pks72/MiamiOmics-scRNA -profile <docker|singularity|pegasus|bridges2|jetstream2|local> \\
          --input samplesheet.csv --species human --outdir results [options]

    Key options (see README / docs/usage.md for all):
      --input               Samplesheet CSV: sample,path[,raw_path,barcodes,format,<metadata>...]
      --species             human | mouse | rat
      --assay_type          cell | nucleus (default mito cap 20% / 5%)
      --ambient_method      soupx | none (SoupX runs only for rows with raw_path)
      --doublet_method      auto | scdblfinder | doubletfinder | none
      --normalization       lognormalize | sctransform
      --integration         harmony | cca | rpca | none      --batch_key <column>
      --cluster_resolutions 0.2,0.5,0.8,1.2                  --cluster_resolution 0.5
      --singler_reference   celldex::<Dataset> | reference .rds | matrix .tsv(.gz)
      --marker_sets         TSV (set, gene) for module-score annotation
      --contrasts           TSV (contrast_id, variable, group_a, group_b[, covariates])
      --de_method           deseq2 | edger
    """.stripIndent()
}

def isUrl(String s) { s ==~ /^(https?|ftp|s3|gs|az):\/\/.*/ }

// resolve a samplesheet path relative to the samplesheet location (URLs untouched)
def resolvePath(String p, java.nio.file.Path base) {
    if (!p) return null
    if (isUrl(p) || p.startsWith('/')) return file(p, checkIfExists: !isUrl(p))
    return file(base.resolve(p).toString(), checkIfExists: true)
}

workflow {
    if (params.help) { helpMessage(); return }
    if (!params.input) { error "Please provide --input <samplesheet.csv> (or use -profile test)" }

    def species_ok = ['human', 'mouse', 'rat']
    if (!(params.species in species_ok)) { error "--species must be one of ${species_ok}" }

    def ss_file        = file(params.input, checkIfExists: true)
    def ss_base        = ss_file.parent
    def contrasts_file = params.contrasts ? file(params.contrasts, checkIfExists: true) : []

    ch_versions = Channel.empty()

    // ---- samplesheet ----------------------------------------------------------------
    SAMPLESHEET_CHECK(ss_file, contrasts_file)
    ch_versions = ch_versions.mix(SAMPLESHEET_CHECK.out.versions)

    ch_rows = SAMPLESHEET_CHECK.out.csv
        .splitCsv(header: true, quote: '"')
        .map { r ->
            [ r.sample, resolvePath(r.path, ss_base), r.barcodes ? resolvePath(r.barcodes, ss_base) : [],
              r.format ?: 'auto', r.raw_path ? resolvePath(r.raw_path, ss_base) : [] ]
        }

    // ---- load -----------------------------------------------------------------------
    LOAD_SAMPLE(ch_rows.map { s, p, bc, fmt, raw -> [ s, p, bc, fmt ] })
    ch_versions = ch_versions.mix(LOAD_SAMPLE.out.versions.first())

    // ---- optional ambient RNA correction --------------------------------------------
    ch_raw = ch_rows.map { s, p, bc, fmt, raw -> [ s, raw ] }
    ch_loaded = LOAD_SAMPLE.out.rds.join(ch_raw)
        .branch { s, rds, raw ->
            soupx: params.ambient_method == 'soupx' && raw
            skip: true
        }
    AMBIENT_SOUPX(ch_loaded.soupx)
    ch_versions = ch_versions.mix(AMBIENT_SOUPX.out.versions.first())
    ch_for_qc = ch_loaded.skip.map { s, rds, raw -> [ s, rds ] }.mix(AMBIENT_SOUPX.out.rds)

    // ---- QC + doublets (per sample) -------------------------------------------------
    def default_mito = [human: null, mouse: null, rat: "${projectDir}/assets/genesets/rat_mt_encoded_genes.txt"]
    def default_ribo = [human: null, mouse: null, rat: "${projectDir}/assets/genesets/rat_ribosomal_genes.txt"]
    def mito_path = params.mito_genes ?: default_mito[params.species]
    def ribo_path = params.ribo_genes ?: default_ribo[params.species]
    QC_SAMPLE(ch_for_qc,
              mito_path ? file(mito_path, checkIfExists: true) : [],
              ribo_path ? file(ribo_path, checkIfExists: true) : [])
    ch_versions = ch_versions.mix(QC_SAMPLE.out.versions.first())

    DOUBLETS(QC_SAMPLE.out.rds)
    ch_versions = ch_versions.mix(DOUBLETS.out.versions.first())

    // ---- merge, normalise, integrate, cluster -----------------------------------------
    // sorted so that the merge order (and hence cell order, PCA, clustering) and the -resume cache key
    // do not depend on which per-sample task finished first
    MERGE_INTEGRATE(DOUBLETS.out.rds.map { s, rds -> rds }.collect(sort: { it.name }), SAMPLESHEET_CHECK.out.csv)
    ch_versions = ch_versions.mix(MERGE_INTEGRATE.out.versions)

    CLUSTER(MERGE_INTEGRATE.out.rds)
    ch_versions = ch_versions.mix(CLUSTER.out.versions)

    MARKERS(CLUSTER.out.rds)
    ch_versions = ch_versions.mix(MARKERS.out.versions)

    // ---- annotation ---------------------------------------------------------------------
    def ref = params.singler_reference ?: ''
    def ref_name = ref.startsWith('celldex::') ? ref : ''
    def ref_file = (ref && !ref_name) ? file(ref, checkIfExists: true) : []
    def marker_sets = params.marker_sets ? file(params.marker_sets, checkIfExists: true) : []
    ANNOTATE(CLUSTER.out.rds, ref_name, ref_file, marker_sets)
    ch_versions = ch_versions.mix(ANNOTATE.out.versions)

    // ---- pseudobulk DE, composition, export ----------------------------------------------
    ch_de_summary = Channel.empty(); ch_de_plots = Channel.empty()
    if (params.contrasts) {
        PSEUDOBULK_DE(ANNOTATE.out.rds, contrasts_file)
        ch_versions = ch_versions.mix(PSEUDOBULK_DE.out.versions)
        ch_de_summary = PSEUDOBULK_DE.out.summary
        ch_de_plots = PSEUDOBULK_DE.out.plots
    }
    COMPOSITION(ANNOTATE.out.rds, contrasts_file)
    ch_versions = ch_versions.mix(COMPOSITION.out.versions)

    EXPORT(ANNOTATE.out.rds)
    ch_versions = ch_versions.mix(EXPORT.out.versions)

    // ---- software versions + report -------------------------------------------------------
    ch_sw = ch_versions
        .unique { it.text }
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", sort: true, newLine: true)

    ch_params = Channel.of(groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params)))
        .collectFile(name: 'params.json', storeDir: "${params.outdir}/pipeline_info")

    ch_report = Channel.empty()
        .mix(LOAD_SAMPLE.out.stats, AMBIENT_SOUPX.out.stats, QC_SAMPLE.out.funnel, QC_SAMPLE.out.thresholds,
             QC_SAMPLE.out.plots.flatten(), DOUBLETS.out.funnel,
             MERGE_INTEGRATE.out.summary, MERGE_INTEGRATE.out.mixing, MERGE_INTEGRATE.out.plots.flatten(),
             CLUSTER.out.summary, CLUSTER.out.plots.flatten(), MARKERS.out.top, MARKERS.out.plots.flatten(),
             ANNOTATE.out.clusters, ANNOTATE.out.extra.flatten(), ch_de_summary, ch_de_plots.flatten(),
             COMPOSITION.out.tables.flatten(), COMPOSITION.out.plots.flatten(), EXPORT.out.summary)
        .filter { f -> !(f.name ==~ /.*\.(tsv\.gz)$/) }
        .collect(sort: { it.name })

    REPORT(ch_report, ch_params, ch_sw)
}

workflow.onComplete {
    log.info(workflow.success
        ? "MiamiOmics-scRNA finished: results in ${params.outdir} (report: ${params.outdir}/miamiomics_scrna_report.html)"
        : "MiamiOmics-scRNA failed; see .nextflow.log and the work directory of the failed task")
}
