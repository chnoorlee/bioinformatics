set.seed(2026)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
lib_dir <- file.path(project_root, ".Rlib")
dir.create(lib_dir, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib_dir, .libPaths()))

cran_packages <- c(
  "BiocManager", "data.table", "digest", "ggplot2", "ggrepel", "patchwork",
  "pheatmap", "R.utils", "jsonlite", "metafor", "RobustRankAggreg",
  "openxlsx", "writexl", "igraph", "ggforce"
)

bioc_packages <- c(
  "DESeq2", "limma", "edgeR", "affy", "affyPLM", "mouse4302cdf",
  "arrayQualityMetrics", "AnnotationDbi", "org.Mm.eg.db",
  "fgsea", "clusterProfiler", "enrichplot", "msigdbr",
  "SingleCellExperiment", "scDblFinder", "glmGamPoi", "scran", "scater",
  "Seurat", "UCell", "AUCell", "ComplexHeatmap"
)

missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran)) {
  install.packages(missing_cran, repos = "https://cloud.r-project.org", lib = lib_dir)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  stop("BiocManager installation failed")
}

missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_bioc)) {
  BiocManager::install(missing_bioc, lib = lib_dir, ask = FALSE, update = FALSE)
}

all_packages <- unique(c(cran_packages, bioc_packages))
status <- data.frame(
  package = all_packages,
  installed = vapply(all_packages, requireNamespace, logical(1), quietly = TRUE),
  version = vapply(
    all_packages,
    function(x) if (requireNamespace(x, quietly = TRUE)) as.character(utils::packageVersion(x)) else NA_character_,
    character(1)
  ),
  stringsAsFactors = FALSE
)

dir.create(file.path(project_root, "results", "tables"), recursive = TRUE, showWarnings = FALSE)
data.table::fwrite(status, file.path(project_root, "results", "tables", "package_install_status.tsv"), sep = "\t")

if (any(!status$installed)) {
  stop("Some required packages are still missing: ", paste(status$package[!status$installed], collapse = ", "))
}

message("All required packages are available in: ", lib_dir)
