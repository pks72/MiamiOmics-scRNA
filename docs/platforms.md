# Running on different platforms

The same pipeline, software versions and parameters run on every platform; only the `-profile` changes.

| Platform | Scheduler | Containers | Command |
|---|---|---|---|
| University of Miami Pegasus | IBM LSF | Apptainer | `nextflow run . -profile pegasus --lsf_project <project> ...` |
| PSC Bridges-2 (NSF ACCESS) | Slurm | Singularity | `nextflow run . -profile bridges2 --slurm_account <allocation> ...` |
| Indiana Jetstream2 (NSF ACCESS) | none (cloud VM) | Docker | `nextflow run . -profile jetstream2 --max_cpus 32 --max_memory 120.GB ...` |
| Linux / macOS workstation | none | Docker | `nextflow run . -profile docker ...` |
| Any HPC with Singularity | site default | Singularity | `nextflow run . -profile singularity ...` |
| Workstation, conda | none | conda (`containers/environment.yml`) | `nextflow run . -profile conda ...` |
| Workstation, tools on PATH | none | none | `nextflow run . -profile local ...` |

Run the built-in test first on any new platform:

```bash
nextflow run . -profile test,docker        # or test,pegasus / test,bridges2 / test,jetstream2
```

Requirements: Nextflow >= 24.04 and Java 17+. Resource defaults are in `conf/base.config`; override them with `-c my_resources.config`.

## Pipeline-specific notes

- The analysis image is `ghcr.io/pks72/miamiomics-scrna:<version>` ([`containers/Dockerfile`](../containers/Dockerfile)). On HPC systems
  where compute nodes cannot reach the internet, pull it once on a login node (`apptainer pull docker://ghcr.io/pks72/miamiomics-scrna:0.9.0`)
  into the directory set by `NXF_APPTAINER_CACHEDIR` / `NXF_SINGULARITY_CACHEDIR`.
- `--singler_reference celldex::<Dataset>` downloads the reference on first use. Without internet on compute nodes, either
  pre-download it into `EXPERIMENT_HUB_CACHE` on a login node or pass a local reference file (`.rds` or `.tsv.gz`).
- `-profile local` uses the R installation on `PATH`. It needs R ≥ 4.4 with the packages listed in `containers/environment.yml`.
