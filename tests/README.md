# Test data

The `test` profile (`conf/test.config`) runs the whole pipeline in a few minutes on public data:

| Item | Source | Size |
|---|---|---|
| Count matrix | 10x Genomics "1k PBMCs from a Healthy Donor (v3 chemistry)", `pbmc_1k_v3_filtered_feature_bc_matrix.h5`, CC BY 4.0, downloaded at run time from `https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/` | 5.4 MB (not stored here) |
| `data/pbmc1k_part{1..4}_barcodes.txt` | Random, seeded, disjoint split of the 1,222 barcodes into 4 pseudo-samples | 23 KB |
| `data/samplesheet_test.csv` | 4 pseudo-samples: pseudo-condition A/B × batch b1/b2 | < 1 KB |
| `data/contrasts_test.tsv` | `B_vs_A`, covariate `batch` | < 1 KB |
| `data/monaco_subset_reference.tsv.gz` | `celldex::MonacoImmuneData()` (Monaco et al. 2019) log-expression restricted to the 706 SingleR classic marker genes, 114 profiles, `label.main` labels | 146 KB |

Everything in `data/` can be regenerated with `tests/make_test_data.R` (needs the 5.4 MB `.h5` and celldex).

**What the test checks.** Each step runs to completion and writes its outputs. The pseudo-samples are random splits of a
single library, so **no real differential expression or composition difference is expected**. The DE step is exercised only for
its mechanics (aggregation, filtering, model fitting, exports).

**Not covered by the test profile.** SoupX needs the raw (all-droplet) matrix of the same library (`pbmc_1k_v3_raw_feature_bc_matrix.h5`,
130 MB). To exercise it, add a `raw_path` column pointing to
`https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_raw_feature_bc_matrix.h5`.

## Unit tests

```bash
Rscript -e 'testthat::test_dir("tests/testthat")'
```

These cover the helper functions in `bin/scrna_utils.R`: MAD thresholds, the mito cap and the MAD = 0 case, species gene patterns
and rat gene lists, pseudobulk aggregation, the adjusted Rand index, GSEA ranking and the argument parsers.
