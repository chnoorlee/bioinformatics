#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(edgeR)
})

dataset <- "GSE211088"
message("[", dataset, "] loading Salmon expected counts")
meta <- read_sample_contract(dataset, "bulk discovery")
stopifnot(nrow(meta) == 10L, sum(meta$condition == "Control") == 5L, sum(meta$condition == "SD") == 5L)

raw <- fread(file.path(project_root, "data", "raw", "GSE211088_RNAseq_gene.txt.gz"))
setnames(raw, 1L, "gene_id")
assert_identical_set(names(raw)[-1L], meta$sample_key, paste0(dataset, " count columns"))
meta <- meta[match(names(raw)[-1L], sample_key)]
stopifnot(!anyNA(meta$sample_key))

sample_cols <- meta$sample_key
raw_counts <- as.matrix(raw[, ..sample_cols])
rownames(raw_counts) <- raw$gene_id
storage.mode(raw_counts) <- "numeric"
stopifnot(all(is.finite(raw_counts)), all(raw_counts >= 0))
integer_fraction <- mean(abs(raw_counts - round(raw_counts)) < 1e-8)

message("[", dataset, "] mapping Ensembl IDs to unambiguous current mouse symbols")
mapped <- map_mouse_ensembl_counts(raw_counts, raw$gene_id)
counts <- mapped$counts
gene_map <- mapped$mapping
setkey(gene_map, symbol)
ann_audit <- rbind(
  mapped$audit[, dataset := dataset],
  data.table(metric = "fraction_values_integer_like", n = integer_fraction, dataset = dataset),
  fill = TRUE
)
write_tsv(ann_audit, paste0(dataset, "_annotation_audit.tsv"))
fwrite(mapped$row_mapping, proc_path(paste0(dataset, "_Ensembl_mapping.tsv.gz")), sep = "\t", quote = FALSE, na = "NA")

y <- DGEList(counts = counts, samples = data.frame(row.names = meta$sample_key))
keep <- rowSums(cpm(y) >= 1) >= 3L
filter_audit <- data.table(
  dataset = dataset,
  input_gene_symbols = nrow(counts),
  passed_cpm_filter = sum(keep),
  removed_by_cpm_filter = sum(!keep),
  rule = "CPM >= 1 in at least 3 of 10 samples"
)
write_tsv(filter_audit, paste0(dataset, "_expression_filter_audit.tsv"))
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y, method = "TMM")

condition <- factor(meta$condition, levels = c("Control", "SD"))
design <- model.matrix(~condition)
stopifnot(qr(design)$rank == ncol(design))
message("[", dataset, "] fitting edgeR quasi-likelihood model for fractional expected counts")
y <- estimateDisp(y, design, robust = TRUE)
fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = "conditionSD")
tt <- topTags(qlf, n = Inf, sort.by = "none")$table
res_dt <- as.data.table(tt, keep.rownames = "symbol")
setnames(res_dt, c("logFC", "logCPM", "F", "PValue", "FDR"),
         c("log2FC", "logCPM", "statistic_F", "PValue", "FDR"))
res_dt <- gene_map[res_dt, on = "symbol"]
setcolorder(res_dt, c("symbol", "entrez_id", "logCPM", "log2FC", "statistic_F", "PValue", "FDR"))
res_dt <- add_deg_status(res_dt)
setorder(res_dt, FDR, PValue)
write_tsv(res_dt, paste0(dataset, "_DEG_all.tsv"))

logcpm <- cpm(y, log = TRUE, prior.count = 2)
fwrite(data.table(symbol = rownames(logcpm), as.data.table(logcpm)),
       proc_path(paste0(dataset, "_TMM_logCPM.tsv.gz")), sep = "\t", quote = FALSE)
write_tsv(data.table(sample_key = rownames(y$samples), y$samples, condition = meta$condition),
          paste0(dataset, "_TMM_normalization_factors.tsv"))

meta_plot <- meta[, .(sample_key, condition, batch)]
qc <- sample_qc_metrics(logcpm, meta_plot, dataset, "edgeR TMM logCPM")
qc[, library_sum := colSums(counts)[sample_key]]
qc[, detected_features := colSums(counts > 0)[sample_key]]
write_tsv(qc, paste0(dataset, "_sample_QC.tsv"))
plot_library_metrics(qc, dataset, paste0("Step3_", dataset, "_library_QC.png"))
plot_pca(logcpm, meta_plot, dataset, paste0("Step3_", dataset, "_PCA.png"))
plot_sample_correlation(logcpm, meta_plot, dataset, paste0("Step3_", dataset, "_sample_correlation.png"))
plot_sample_dendrogram(logcpm, meta_plot, dataset, paste0("Step3_", dataset, "_sample_clustering.png"))
plot_volcano(res_dt, dataset, paste0("Step3_", dataset, "_volcano.png"))
plot_deg_heatmap(logcpm, res_dt, meta_plot, dataset, paste0("Step3_", dataset, "_top50_heatmap.png"))

summary_dt <- write_deg_summary(
  res_dt, dataset, nrow(res_dt), nrow(raw_counts), paste0(dataset, "_DEG_summary.tsv")
)
saveRDS(
  list(de = res_dt, logCPM = logcpm, dge = y, metadata = meta_plot,
       annotation_audit = ann_audit, expression_filter = filter_audit),
  proc_path(paste0(dataset, "_bulk_analysis.rds")), compress = "xz"
)
write_session_snapshot(paste0(dataset, "_sessionInfo.txt"))
message("[", dataset, "] complete: ", summary_dt$total_deg, " DEGs (",
        summary_dt$upregulated, " up, ", summary_dt$downregulated, " down)")
