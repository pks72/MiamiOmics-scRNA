# Upstream: from FASTQ to count matrices with nf-core/scrnaseq

MiamiOmics-scRNA does not reimplement alignment and UMI counting. The community pipeline
[nf-core/scrnaseq](https://nf-co.re/scrnaseq) already does this well (STARsolo, Cell Ranger, alevin-fry/simpleaf,
kallisto|bustools), and it runs on the same platforms through this repository's configuration files.

## 1. Run nf-core/scrnaseq with a MiamiOmics platform config

nf-core pipelines accept extra configuration with `-c`. Combine nf-core's container profile with the scheduler
settings from this repository's `conf/` directory:

```bash
git clone https://github.com/pks72/MiamiOmics-scRNA.git   # for the conf/ files

# University of Miami Pegasus (LSF + Apptainer)
nextflow run nf-core/scrnaseq -r <version> -profile apptainer \
    -c MiamiOmics-scRNA/conf/pegasus.config --lsf_project <project> \
    --input fastq_samplesheet.csv --aligner star --protocol 10XV3 \
    --fasta genome.fa --gtf genes.gtf --outdir upstream

# PSC Bridges-2 (Slurm + Singularity)
nextflow run nf-core/scrnaseq -r <version> -profile singularity \
    -c MiamiOmics-scRNA/conf/bridges2.config --slurm_account <allocation> \
    --input fastq_samplesheet.csv --aligner cellranger --cellranger_index <refdata-gex-...> --outdir upstream

# Jetstream2 VM (Docker)
nextflow run nf-core/scrnaseq -r <version> -profile docker \
    -c MiamiOmics-scRNA/conf/jetstream2.config \
    --input fastq_samplesheet.csv --aligner alevin --genome_fasta genome.fa --gtf genes.gtf --outdir upstream
```

Pin `-r` to a released nf-core/scrnaseq version and record it. The nf-core samplesheet columns (`sample,fastq_1,fastq_2,expected_cells`)
and the parameters for each aligner are documented at <https://nf-co.re/scrnaseq/usage>. Nextflow may warn that the MiamiOmics-specific
parameters (`--lsf_project`, `--slurm_account`) are unknown to nf-core; this is expected, because they are used by the config file.

Single-nucleus data: count intronic reads (STARsolo `GeneFull`, Cell Ranger ≥ 7 includes introns by default).
Check how your nf-core/scrnaseq version exposes this option.

## 2. Point the MiamiOmics samplesheet at the matrices

Exact output paths depend on the aligner and the nf-core/scrnaseq version (see <https://nf-co.re/scrnaseq/output>). Typical locations:

| Aligner | Filtered matrix for `path` | Raw matrix for `raw_path` (SoupX) | `format` |
|---|---|---|---|
| Cell Ranger | `cellranger/count/<sample>/outs/filtered_feature_bc_matrix.h5` | `.../outs/raw_feature_bc_matrix.h5` | `10x_h5` |
| STARsolo | `star/<sample>/<sample>.Solo.out/Gene/filtered/` (or `GeneFull/` for nuclei) | `.../Gene/raw/` | `10x_mtx` |
| alevin-fry / simpleaf | the 10x-style mtx directory written by the pipeline | — | `10x_mtx` |

nf-core/scrnaseq also writes `.h5ad` / `.rds` conversions. MiamiOmics-scRNA reads the count matrices directly instead, so that
every sample goes through the same per-sample QC.

Example `samplesheet.csv` for MiamiOmics-scRNA after a Cell Ranger run:

```csv
sample,path,raw_path,condition,batch
S1,upstream/cellranger/count/S1/outs/filtered_feature_bc_matrix.h5,upstream/cellranger/count/S1/outs/raw_feature_bc_matrix.h5,control,run1
S2,upstream/cellranger/count/S2/outs/filtered_feature_bc_matrix.h5,upstream/cellranger/count/S2/outs/raw_feature_bc_matrix.h5,treated,run1
```

## 3. Run MiamiOmics-scRNA on the same platform

```bash
nextflow run pks72/MiamiOmics-scRNA -profile pegasus --lsf_project <project> \
    --input samplesheet.csv --contrasts contrasts.tsv --species human --batch_key batch --outdir downstream
```

Keep `pipeline_info/` from both runs, because together they record every tool version from FASTQ to results.
