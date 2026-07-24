set.seed(2026)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
lib_dir <- file.path(project_root, ".Rlib")
if (dir.exists(lib_dir)) .libPaths(c(lib_dir, .libPaths()))

if (!requireNamespace("data.table", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) {
  stop("data.table and digest are required")
}

metadata_dir <- file.path(project_root, "data", "metadata")
tables_dir <- file.path(project_root, "results", "tables")
config_dir <- file.path(project_root, "config")
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)

raw_meta <- data.table::fread(
  file.path(metadata_dir, "GEO_SOFT_sample_metadata_raw.tsv"),
  data.table = FALSE, na.strings = c("", "NA")
)

extract_characteristic <- function(x, key) {
  pattern <- paste0("(?:^| \\| )", key, ":\\s*([^|]+)")
  hit <- regexec(pattern, x, ignore.case = TRUE, perl = TRUE)
  pieces <- regmatches(x, hit)
  vapply(pieces, function(z) if (length(z) >= 2L) trimws(z[2]) else NA_character_, character(1))
}

base_columns <- c(
  "dataset", "gsm", "sample_key", "title", "species", "strain", "sex", "age",
  "brain_region", "assay", "condition", "phenotype", "intervention", "batch",
  "cohort", "biological_unit", "source_file", "analysis_role", "analysis_include",
  "exclusion_reason", "mapping_provenance"
)

make_frame <- function(n) {
  out <- as.data.frame(matrix(NA_character_, nrow = n, ncol = length(base_columns)), stringsAsFactors = FALSE)
  names(out) <- base_columns
  out
}

# GSE166831: whole hippocampus, integer counts, balanced batch 1/2.
x <- raw_meta[raw_meta$dataset == "GSE166831", ]
g166 <- make_frame(nrow(x))
g166$dataset <- "GSE166831"
g166$gsm <- x$gsm
g166$sample_key <- x$title
g166$title <- x$title
g166$species <- x$organism_ch1
g166$strain <- extract_characteristic(x$characteristics_ch1, "strain")
g166$sex <- NA_character_
g166$age <- NA_character_
g166$brain_region <- "whole hippocampus"
g166$assay <- "bulk RNA-seq; integer gene counts"
g166$condition <- ifelse(grepl("^SD", x$title), "SD", "Control")
g166$phenotype <- g166$condition
g166$batch <- extract_characteristic(x$characteristics_ch1, "batch")
g166$biological_unit <- "individual mouse"
g166$source_file <- "GSE166831_counts_all.csv.gz"
g166$analysis_role <- "SD bulk discovery; hippocampus"
g166$analysis_include <- "TRUE"
g166$mapping_provenance <- "SOFT title matches count-matrix column"

# GSE33302: hippocampal Affymetrix Mouse Genome 430 2.0 arrays.
x <- raw_meta[raw_meta$dataset == "GSE33302", ]
g333 <- make_frame(nrow(x))
g333$dataset <- "GSE33302"
g333$gsm <- x$gsm
g333$sample_key <- x$gsm
g333$title <- x$title
g333$species <- x$organism_ch1
g333$strain <- extract_characteristic(x$characteristics_ch1, "genotype")
g333$age <- extract_characteristic(x$characteristics_ch1, "age")
g333$brain_region <- extract_characteristic(x$characteristics_ch1, "tissue")
g333$assay <- "Affymetrix Mouse Genome 430 2.0 raw CEL; GPL1261"
g333$condition <- ifelse(grepl("non-sleep", x$title, ignore.case = TRUE), "Control", "SD")
g333$phenotype <- g333$condition
g333$biological_unit <- "individual mouse"
g333$source_file <- paste0(x$gsm, ".CEL.gz")
g333$analysis_role <- "SD bulk discovery; hippocampus"
g333$analysis_include <- "TRUE"
g333$mapping_provenance <- "SOFT GSM matches CEL filename"

# GSE211088 bulk: Salmon gene-level expected counts are non-integer.
x_all <- raw_meta[raw_meta$dataset == "GSE211088", ]
x <- x_all[grepl("\\[RNA-Seq\\]", x_all$title), ]
replicate_number <- as.integer(sub(".*replicate ([0-9]+).*", "\\1", x$title, ignore.case = TRUE))
is_control <- grepl("homecage control", x$title, ignore.case = TRUE)
g211_bulk <- make_frame(nrow(x))
g211_bulk$dataset <- "GSE211088"
g211_bulk$gsm <- x$gsm
g211_bulk$sample_key <- ifelse(
  is_control,
  paste0("WTHC5_PFC_", replicate_number),
  paste0("WTSD5_PFC_", replicate_number)
)
g211_bulk$title <- x$title
g211_bulk$species <- x$organism_ch1
g211_bulk$strain <- extract_characteristic(x$characteristics_ch1, "strain")
g211_bulk$sex <- extract_characteristic(x$characteristics_ch1, "Sex")
g211_bulk$age <- extract_characteristic(x$characteristics_ch1, "age")
g211_bulk$brain_region <- "prefrontal cortex"
g211_bulk$assay <- "bulk RNA-seq; Salmon gene expected counts"
g211_bulk$condition <- ifelse(is_control, "Control", "SD")
g211_bulk$phenotype <- g211_bulk$condition
g211_bulk$biological_unit <- "individual mouse"
g211_bulk$source_file <- "GSE211088_RNAseq_gene.txt.gz"
g211_bulk$analysis_role <- "SD bulk discovery; cross-region PFC"
g211_bulk$analysis_include <- "TRUE"
g211_bulk$mapping_provenance <- "SOFT condition/replicate deterministically mapped to author matrix column"

# GSE211088 snRNA-seq: series-level ZIP filenames encode C (control) or E (experimental/SD).
x <- x_all[grepl("\\[snRNA-Seq\\]", x_all$title), ]
control_gsm <- x$gsm[grepl("homecage control", x$title, ignore.case = TRUE)]
sd_gsm <- x$gsm[grepl("sleep deprivation", x$title, ignore.case = TRUE)]
control_titles <- x$title[grepl("homecage control", x$title, ignore.case = TRUE)]
sd_titles <- x$title[grepl("sleep deprivation", x$title, ignore.case = TRUE)]
files_control <- c("snRNA-seq_UMI_sample1C.txt", "snRNA-seq_UMI_sample3C.txt", "snRNA-seq_UMI_sample5C.txt")
files_sd <- c("snRNA-seq_UMI_sample2E.txt", "snRNA-seq_UMI_sample4E.txt", "snRNA-seq_UMI_sample8E.txt")
g211_sn <- make_frame(6L)
g211_sn$dataset <- "GSE211088"
g211_sn$gsm <- c(control_gsm, sd_gsm)
g211_sn$sample_key <- sub("^snRNA-seq_UMI_(.*)\\.txt$", "\\1", c(files_control, files_sd))
g211_sn$title <- c(control_titles, sd_titles)
g211_sn$species <- "Mus musculus"
g211_sn$strain <- "C57BL6/J"
g211_sn$sex <- "male"
g211_sn$age <- "8-12 weeks"
g211_sn$brain_region <- "prefrontal cortex"
g211_sn$assay <- "snRNA-seq; Salmon alevin UMI matrix"
g211_sn$condition <- rep(c("Control", "SD"), each = 3L)
g211_sn$phenotype <- g211_sn$condition
g211_sn$biological_unit <- "individual mouse"
g211_sn$source_file <- c(files_control, files_sd)
g211_sn$analysis_role <- "cell localization; sample-level pseudobulk"
g211_sn$analysis_include <- "TRUE"
g211_sn$mapping_provenance <- paste(
  "Series-level ZIP does not link members to GSM; C/E suffix fixes condition and",
  "within-condition numeric order is paired to SOFT biological replicate order"
)

# GSE109315: retain all samples in the contract, but only pre-specified regions/strains enter analysis.
x <- raw_meta[raw_meta$dataset == "GSE109315", ]
g109 <- make_frame(nrow(x))
g109$dataset <- "GSE109315"
g109$gsm <- x$gsm
g109$sample_key <- sub("_.*$", "", x$title)
g109$title <- x$title
g109$species <- x$organism_ch1
g109$strain <- extract_characteristic(x$characteristics_ch1, "strain")
g109$sex <- extract_characteristic(x$characteristics_ch1, "Sex")
g109$age <- extract_characteristic(x$characteristics_ch1, "age on dissection")
g109$brain_region <- ifelse(
  grepl("medial prefrontal", x$source_name_ch1, ignore.case = TRUE), "mPFC",
  ifelse(grepl("ventral hippocampus", x$source_name_ch1, ignore.case = TRUE), "vHPC", "BNST")
)
g109$assay <- "bulk RNA-seq; author TMM/voom logCPM with ComBat"
g109$condition <- extract_characteristic(x$characteristics_ch1, "csds phenotype")
g109$phenotype <- g109$condition
g109$biological_unit <- "individual mouse"
g109$source_file <- paste0("GSE109315_", g109$brain_region, "_counts_logCPM.txt.gz")
is_c57 <- grepl("C57BL/6", g109$strain, fixed = TRUE)
is_dba <- grepl("DBA/2", g109$strain, fixed = TRUE)
g109$analysis_role <- ifelse(
  g109$brain_region == "mPFC" & is_c57, "stress susceptibility primary; C57BL/6 mPFC",
  ifelse(
    g109$brain_region == "vHPC" & is_c57, "stress susceptibility auxiliary; C57BL/6 vHPC",
    ifelse(g109$brain_region == "vHPC" & is_dba, "stress susceptibility auxiliary; DBA/2 vHPC", "not used")
  )
)
g109$analysis_include <- ifelse(g109$analysis_role == "not used", "FALSE", "TRUE")
g109$exclusion_reason <- ifelse(
  g109$analysis_include == "TRUE", NA_character_,
  ifelse(g109$brain_region == "BNST", "BNST is outside the pre-specified validation scope", "DBA/2 mPFC excluded from primary balanced C57BL/6 design")
)
g109$mapping_provenance <- "SOFT title prefix matches author logCPM matrix column"

# GSE275205: each of the eight libraries is one independent three-mouse pool.
x <- raw_meta[raw_meta$dataset == "GSE275205", ]
g275 <- make_frame(nrow(x))
g275$dataset <- "GSE275205"
g275$gsm <- x$gsm
g275$sample_key <- sub(".*_(c[12]|s[12]|cp[12]|sp[12])_.*", "\\1", x$supplementary_file)
g275$title <- x$title
g275$species <- x$organism_ch1
g275$brain_region <- "hippocampus"
g275$assay <- "10x scRNA-seq raw counts"
g275$condition <- ifelse(grepl("RSD", x$title), "Stress", "Control")
g275$phenotype <- g275$condition
g275$intervention <- ifelse(grepl("PLX", x$title), "PLX", "Vehicle")
g275$cohort <- sub("Cohort ([12]).*", "\\1", x$title)
g275$biological_unit <- "pooled hippocampi from 3 mice; cohort-level library"
g275$source_file <- paste0(x$gsm, "_", g275$sample_key, "_{barcodes,features,matrix}")
g275$analysis_role <- "microglia intervention auxiliary evidence"
g275$analysis_include <- "TRUE"
g275$mapping_provenance <- "SOFT supplementary filenames match RAW archive members"

sample_contract <- data.table::rbindlist(
  list(g166, g333, g211_bulk, g211_sn, g109, g275), fill = TRUE, use.names = TRUE
)
sample_contract <- sample_contract[, base_columns, with = FALSE]
sample_contract$analysis_include <- as.logical(sample_contract$analysis_include)
sample_contract <- sample_contract[order(sample_contract$dataset, sample_contract$assay, sample_contract$gsm), ]

contract <- data.frame(
  key = c(
    "contract_version", "random_seed", "multiple_testing", "bulk_deg_fdr",
    "bulk_deg_abs_log2fc", "gse166831_method", "gse166831_design",
    "gse166831_expression_filter", "gse33302_method", "gse33302_annotation",
    "gse211088_bulk_method", "gse211088_bulk_expression_filter",
    "meta_method", "meta_gene_input", "meta_significance", "sd_core_definition",
    "sd_cross_region_definition", "gsea_input", "gsea_databases",
    "gse109315_primary", "gse109315_auxiliary", "snrna_qc",
    "scrna_qc", "doublet_method", "celltype_statistics", "pseudobulk_min_cells",
    "gse275205_inference_limit", "candidate_A_definition", "candidate_B_definition",
    "prohibited_analyses"
  ),
  value = c(
    "1.0", "2026", "Benjamini-Hochberg", "0.05", "0.25",
    "DESeq2", "~ batch + condition", "CPM >= 1 in at least 5 of 18 samples",
    "RMA + limma", "GPL1261 current NCBI annotation; ambiguous and one-to-many probes removed; duplicate genes averaged",
    "edgeR quasi-likelihood for non-integer Salmon expected counts", "CPM >= 1 in at least 3 of 10 samples",
    "direction-aware Robust Rank Aggregation separately for up and down genes",
    "all genes passing dataset-specific expression filters; not DEG-only",
    "RRA BH-FDR < 0.05 and same direction in at least 2 bulk datasets",
    "two hippocampal datasets concordant and Meta FDR < 0.05",
    "SD core plus GSE211088 PFC same direction",
    "complete ranked statistics", "Hallmark; Reactome; GO Biological Process; KEGG",
    "C57BL/6 mPFC: susceptible-control; susceptible-resilient; resilient-control",
    "C57BL/6 and DBA/2 vHPC analyzed separately; effect-direction support only",
    "detected genes >= 200; mitochondrial fraction < 5%; upper library/features >3 MAD excluded",
    "detected genes >= 200; mitochondrial fraction < 15%; upper library/features >3 MAD excluded",
    "scDblFinder within each sample", "animal/pool-level pseudobulk with edgeR; cells are not replicates",
    "20 cells per biological unit and cell type",
    "two independent pooled libraries per group; mechanism-support only, never primary discovery",
    "Meta significant; hippocampal concordant; GSE109315 susceptibility support; >=1 single-cell support; feasible antibody/intervention",
    "strong bulk and susceptibility evidence but incomplete single-cell/PLX support",
    "no five-way Venn; no cross-dataset ComBat merge; no ML/ROC; no WGCNA; no cell-level pseudoreplication; no predefined P2RX7/NLRP3 screen"
  ),
  rationale = c(
    "Frozen before differential results", "All random procedures", "All multiplicity-controlled tests",
    "Specification threshold", "Specification threshold", "Integer raw counts", "Balanced known within-dataset batch",
    "Majority of the smaller group", "Raw CEL files", "Avoid ambiguous probe mappings",
    "Salmon expected counts contain fractions and must not be forced into DESeq2", "Majority of the smaller group",
    "Requested integration strategy", "Avoid significance-filter bias", "Pre-specified stable signal rule",
    "Hippocampal reproducibility", "Cross-region upgrade", "Avoid cutoff-dependent pathway tests",
    "Requested databases", "Balanced primary design", "Small susceptible vHPC groups",
    "Nuclear RNA QC", "Whole-cell RNA QC", "Sample-wise doublet detection", "Correct biological replication",
    "Avoid unstable pseudobulk strata", "Pooled n=2 limitation", "Specification A grade", "Specification B grade",
    "Explicitly prohibited in source specification"
  ),
  stringsAsFactors = FALSE
)

write_frozen <- function(object, path, sep = "\t") {
  temp <- paste0(path, ".candidate")
  data.table::fwrite(object, temp, sep = sep, quote = FALSE, na = "NA")
  candidate_hash <- digest::digest(temp, file = TRUE, algo = "sha256", serialize = FALSE)
  hash_path <- paste0(path, ".sha256")

  if (file.exists(path)) {
    current_hash <- digest::digest(path, file = TRUE, algo = "sha256", serialize = FALSE)
    unlink(temp)
    if (!identical(current_hash, candidate_hash)) {
      stop("Frozen artifact would change: ", path)
    }
  } else if (!file.rename(temp, path)) {
    stop("Could not create frozen artifact: ", path)
  }
  writeLines(paste(candidate_hash, basename(path)), hash_path, useBytes = TRUE)
  invisible(candidate_hash)
}

sample_hash <- write_frozen(sample_contract, file.path(metadata_dir, "sample_contract_frozen.tsv"))
analysis_hash <- write_frozen(contract, file.path(config_dir, "analysis_contract_frozen.tsv"))

data.table::fwrite(sample_contract, file.path(tables_dir, "sample_contract_frozen.tsv"), sep = "\t", na = "NA")
inventory <- sample_contract[, .N, by = .(dataset, assay, brain_region, strain, condition, intervention, analysis_role, analysis_include)]
data.table::fwrite(inventory, file.path(tables_dir, "sample_inventory_by_group.tsv"), sep = "\t", na = "NA")

message("Frozen sample contract SHA-256: ", sample_hash)
message("Frozen analysis contract SHA-256: ", analysis_hash)
