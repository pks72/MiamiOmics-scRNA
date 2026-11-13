# MiamiOmics-scRNA analysis image
#   Build:  docker build -t ghcr.io/pks72/miamiomics-scrna:0.9.0 -f containers/Dockerfile .
#   Push:   docker push ghcr.io/pks72/miamiomics-scrna:0.9.0
#   Apptainer/Singularity: pulled automatically from ghcr.io by Nextflow (docker://...),
#   or build locally with containers/Singularity.def.
# Base: official Bioconductor image (R 4.5, Bioconductor 3.22), linux/amd64 + arm64.
FROM bioconductor/bioconductor_docker:RELEASE_3_22

LABEL org.opencontainers.image.title="miamiomics-scrna" \
      org.opencontainers.image.description="R/Seurat environment for the MiamiOmics-scRNA Nextflow pipeline" \
      org.opencontainers.image.source="https://github.com/pks72/MiamiOmics-scRNA" \
      org.opencontainers.image.licenses="MIT" \
      org.opencontainers.image.version="0.9.0"

RUN apt-get update && apt-get install -y --no-install-recommends libhdf5-dev libglpk-dev procps \
    && rm -rf /var/lib/apt/lists/*

# CRAN packages (posit package manager binaries via the base image's repos setting)
RUN Rscript -e 'install.packages(c("Seurat", "SeuratObject", "harmony", "SoupX", "optparse", "yaml", \
      "data.table", "ggplot2", "patchwork", "jsonlite", "hdf5r", "RANN", "testthat", "remotes"), Ncpus = 4)'

# Bioconductor packages
RUN Rscript -e 'BiocManager::install(c("SingleR", "celldex", "scDblFinder", "DESeq2", "edgeR", "limma", \
      "speckle", "glmGamPoi", "SingleCellExperiment", "zellkonverter", "BiocParallel"), ask = FALSE, update = FALSE, Ncpus = 4)'

# GitHub-only packages (TODO before release: pin to commit SHAs, e.g. "immunogenomics/presto@<sha>")
RUN Rscript -e 'remotes::install_github("immunogenomics/presto", upgrade = "never"); \
      remotes::install_github("chris-mcginnis-ucsf/DoubletFinder", upgrade = "never")'

# Fail the build if any required package is missing
RUN Rscript -e 'pk <- c("Seurat","harmony","SoupX","optparse","yaml","data.table","ggplot2","jsonlite","hdf5r","RANN", \
      "SingleR","celldex","scDblFinder","DESeq2","edgeR","speckle","glmGamPoi","zellkonverter","presto","DoubletFinder"); \
      miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]; if (length(miss)) stop("missing: ", paste(miss, collapse = ", "))'

# Pre-create zellkonverter's Python environment so that .h5ad export works offline on HPC nodes
RUN Rscript -e 'sce <- SingleCellExperiment::SingleCellExperiment(list(X = matrix(1:4, 2, dimnames = list(c("a","b"), c("c1","c2"))))); \
      zellkonverter::writeH5AD(sce, tempfile(fileext = ".h5ad"))' || true

# celldex references are downloaded on first use; point ExperimentHub's cache to a writable path
ENV EXPERIMENT_HUB_CACHE=/tmp/ExperimentHub
