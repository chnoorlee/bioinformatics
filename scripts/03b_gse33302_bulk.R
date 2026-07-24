#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(affy)
  library(affyPLM)
  library(limma)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
})

dataset <- "GSE33302"
meta <- read_sample_contract(dataset)
stopifnot(nrow(meta) == 17L, sum(meta$condition == "Control") == 9L, sum(meta$condition == "SD") == 8L)

cel_dir <- proc_path("GSE33302_CEL")
dir.create(cel_dir, recursive = TRUE, showWarnings = FALSE)
cel_files <- list.files(cel_dir, pattern = "\\.CEL(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
if (length(cel_files) != 17L) {
  message("[", dataset, "] extracting official CEL archive")
  utils::untar(file.path(project_root, "data", "raw", "GSE33302_RAW.tar"), exdir = cel_dir)
  cel_files <- list.files(cel_dir, pattern = "\\.CEL(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
}
stopifnot(length(cel_files) == 17L)
gsm_from_file <- sub("\\.CEL(\\.gz)?$", "", basename(cel_files), ignore.case = TRUE)
assert_identical_set(gsm_from_file, meta$gsm, paste0(dataset, " CEL files"))
cel_files <- cel_files[match(meta$gsm, gsm_from_file)]

if (!requireNamespace("mouse4302cdf", quietly = TRUE)) {
  stop("mouse4302cdf is required. Run scripts/00_install_packages.R before this analysis.")
}
message("[", dataset, "] reading 17 raw CEL files and fitting RMA")
abatch <- ReadAffy(filenames = cel_files, cdfname = "mouse4302cdf")
sampleNames(abatch) <- meta$gsm
meta[, sample_key := gsm]
stopifnot(identical(sampleNames(abatch), meta$sample_key))

raw_log2 <- log2(exprs(abatch))
open_png(paste0("Step3_", dataset, "_raw_boxplot.png"), 8.5, 5.5)
boxplot(raw_log2, las = 2, outline = FALSE, col = ifelse(meta$condition == "SD", "#FCA5A5", "#93C5FD"),
        main = paste0(dataset, ": raw log2 probe intensities"), ylab = "log2 intensity")
dev.off()
open_png(paste0("Step3_", dataset, "_raw_density.png"), 7.2, 5.3)
limma::plotDensities(raw_log2, group = factor(meta$condition),
                     main = paste0(dataset, ": raw intensity distributions"), legend = "topright")
dev.off()

eset <- rma(abatch, verbose = FALSE)
expr_probe <- exprs(eset)
colnames(expr_probe) <- meta$sample_key
open_png(paste0("Step3_", dataset, "_RMA_boxplot.png"), 8.5, 5.5)
boxplot(expr_probe, las = 2, outline = FALSE, col = ifelse(meta$condition == "SD", "#FCA5A5", "#93C5FD"),
        main = paste0(dataset, ": RMA-normalized probe expression"), ylab = "RMA log2 expression")
dev.off()
open_png(paste0("Step3_", dataset, "_RMA_density.png"), 7.2, 5.3)
limma::plotDensities(expr_probe, group = factor(meta$condition),
                     main = paste0(dataset, ": RMA-normalized distributions"), legend = "topright")
dev.off()

message("[", dataset, "] fitting probe-level models for RLE/NUSE diagnostics")
plm <- fitPLM(abatch)
open_png(paste0("Step3_", dataset, "_RLE.png"), 8.5, 5.5)
RLE(plm, main = paste0(dataset, ": Relative Log Expression"), las = 2)
dev.off()
open_png(paste0("Step3_", dataset, "_NUSE.png"), 8.5, 5.5)
NUSE(plm, main = paste0(dataset, ": Normalized Unscaled Standard Errors"), las = 2)
dev.off()

message("[", dataset, "] parsing GPL1261 annotation and removing ambiguous probes")
gpl_file <- file.path(project_root, "data", "raw", "GPL1261.annot.gz")
prefix <- readLines(gzfile(gpl_file, open = "rt"), n = 100L, warn = FALSE)
begin <- grep("^!platform_table_begin$", prefix)
if (length(begin) != 1L) stop("Could not locate !platform_table_begin in GPL1261 annotation")
gpl <- fread(gpl_file, skip = begin, header = TRUE, sep = "\t", quote = "", fill = TRUE)
required_cols <- c("ID", "Gene ID")
if (!all(required_cols %in% names(gpl))) stop("GPL1261 annotation is missing required columns")
ann <- gpl[, .(probe_id = ID, gene_id_raw = trimws(`Gene ID`))]
ann[, single_entrez := grepl("^[0-9]+$", gene_id_raw)]
ann_single <- ann[single_entrez == TRUE, .(probe_id, ENTREZID = gene_id_raw)]

emap <- AnnotationDbi::select(
  org.Mm.eg.db, keys = unique(ann_single$ENTREZID), keytype = "ENTREZID", columns = "SYMBOL"
)
emap <- unique(as.data.table(emap)[!is.na(SYMBOL) & nzchar(SYMBOL), .(ENTREZID, SYMBOL)])
ecard <- emap[, .(n_symbols = uniqueN(SYMBOL)), by = ENTREZID]
emap <- emap[ENTREZID %in% ecard[n_symbols == 1, ENTREZID]]
probe_map <- merge(ann_single, emap, by = "ENTREZID", all.x = FALSE, all.y = FALSE)
probe_map <- unique(probe_map[probe_id %in% rownames(expr_probe), .(probe_id, ENTREZID, symbol = SYMBOL)])
pcard <- probe_map[, .(n_symbols = uniqueN(symbol)), by = probe_id]
probe_map <- probe_map[probe_id %in% pcard[n_symbols == 1, probe_id]]
setorder(probe_map, probe_id)

expr_annotated <- expr_probe[probe_map$probe_id, , drop = FALSE]
gene_expr <- limma::avereps(expr_annotated, ID = probe_map$symbol)
stopifnot(!anyDuplicated(rownames(gene_expr)))
ann_audit <- data.table(
  dataset = dataset,
  metric = c(
    "RMA_probe_sets", "GPL_annotation_rows", "single_entrez_probe_rows",
    "current_unambiguous_symbol_probe_rows", "output_unique_gene_symbols"
  ),
  n = c(nrow(expr_probe), nrow(ann), nrow(ann_single), nrow(probe_map), nrow(gene_expr))
)
write_tsv(ann_audit, paste0(dataset, "_annotation_audit.tsv"))
write_tsv(probe_map, paste0(dataset, "_probe_to_current_symbol.tsv"))
fwrite(data.table(symbol = rownames(gene_expr), as.data.table(gene_expr)),
       proc_path(paste0(dataset, "_RMA_gene_expression.tsv.gz")), sep = "\t", quote = FALSE)

condition <- factor(meta$condition, levels = c("Control", "SD"))
design <- model.matrix(~0 + condition)
colnames(design) <- levels(condition)
stopifnot(qr(design)$rank == ncol(design))
contrast <- makeContrasts(SD_vs_Control = SD - Control, levels = design)
fit <- lmFit(gene_expr, design)
fit <- contrasts.fit(fit, contrast)
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
tt <- topTable(fit, coef = "SD_vs_Control", number = Inf, sort.by = "none")
res_dt <- as.data.table(tt, keep.rownames = "symbol")
setnames(res_dt, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
         c("log2FC", "AveExpr", "statistic_t", "PValue", "FDR", "log_odds"))
symbol_entrez <- unique(probe_map[, .(symbol, entrez_id = ENTREZID)])
symbol_entrez <- symbol_entrez[order(symbol, entrez_id), .SD[1], by = symbol]
res_dt <- symbol_entrez[res_dt, on = "symbol"]
setcolorder(res_dt, c("symbol", "entrez_id", "AveExpr", "log2FC", "statistic_t", "PValue", "FDR", "log_odds"))
res_dt <- add_deg_status(res_dt)
setorder(res_dt, FDR, PValue)
write_tsv(res_dt, paste0(dataset, "_DEG_all.tsv"))

meta_plot <- meta[, .(sample_key, condition, batch)]
qc <- sample_qc_metrics(gene_expr, meta_plot, dataset, "RMA gene-level log2 expression")
qc[, library_sum := colSums(exprs(abatch))[sample_key]]
qc[, detected_features := nrow(expr_probe)]
write_tsv(qc, paste0(dataset, "_sample_QC.tsv"))
plot_library_metrics(qc, dataset, paste0("Step3_", dataset, "_library_QC.png"))
plot_pca(gene_expr, meta_plot, dataset, paste0("Step3_", dataset, "_PCA.png"))
plot_sample_correlation(gene_expr, meta_plot, dataset, paste0("Step3_", dataset, "_sample_correlation.png"))
plot_sample_dendrogram(gene_expr, meta_plot, dataset, paste0("Step3_", dataset, "_sample_clustering.png"))
plot_volcano(res_dt, dataset, paste0("Step3_", dataset, "_volcano.png"))
plot_deg_heatmap(gene_expr, res_dt, meta_plot, dataset, paste0("Step3_", dataset, "_top50_heatmap.png"))

aqm_dir <- file.path(project_root, "results", "qc", "GSE33302_arrayQualityMetrics")
aqm_status <- tryCatch({
  Biobase::pData(eset) <- data.frame(
    Group = meta$condition, row.names = meta$sample_key, stringsAsFactors = FALSE
  )
  arrayQualityMetrics::arrayQualityMetrics(eset, outdir = aqm_dir, force = TRUE, do.logtransform = FALSE)
  "completed"
}, error = function(e) paste0("failed: ", conditionMessage(e)))
write_tsv(data.table(dataset = dataset, arrayQualityMetrics_status = aqm_status),
          paste0(dataset, "_arrayQualityMetrics_status.tsv"))

summary_dt <- write_deg_summary(
  res_dt, dataset, nrow(res_dt), nrow(expr_probe), paste0(dataset, "_DEG_summary.tsv")
)
saveRDS(
  list(de = res_dt, expression = gene_expr, metadata = meta_plot,
       annotation_audit = ann_audit, probe_map = probe_map, sample_qc = qc,
       arrayQualityMetrics_status = aqm_status),
  proc_path(paste0(dataset, "_bulk_analysis.rds")), compress = "xz"
)
write_session_snapshot(paste0(dataset, "_sessionInfo.txt"))
message("[", dataset, "] complete: ", summary_dt$total_deg, " DEGs (",
        summary_dt$upregulated, " up, ", summary_dt$downregulated, " down); AQM ", aqm_status)

