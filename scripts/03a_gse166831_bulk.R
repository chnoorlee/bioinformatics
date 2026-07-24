#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
})

dataset <- "GSE166831"
message("[", dataset, "] loading integer counts")
meta <- read_sample_contract(dataset)
meta <- meta[grepl("integer", assay, ignore.case = TRUE)]
stopifnot(nrow(meta) == 18L, sum(meta$condition == "Control") == 9L, sum(meta$condition == "SD") == 9L)

raw <- fread(file.path(project_root, "data", "raw", "GSE166831_counts_all.csv.gz"))
setnames(raw, 1L, "gene_id")
assert_identical_set(names(raw)[-1L], meta$sample_key, paste0(dataset, " count columns"))
meta <- meta[match(names(raw)[-1L], sample_key)]
stopifnot(!anyNA(meta$sample_key))

sample_cols <- meta$sample_key
raw_counts <- as.matrix(raw[, ..sample_cols])
rownames(raw_counts) <- raw$gene_id
storage.mode(raw_counts) <- "integer"

message("[", dataset, "] mapping Ensembl IDs to unambiguous current mouse symbols")
mapped <- map_mouse_ensembl_counts(raw_counts, raw$gene_id)
counts <- mapped$counts
storage.mode(counts) <- "integer"
gene_map <- mapped$mapping
setkey(gene_map, symbol)
write_tsv(mapped$audit[, dataset := dataset], paste0(dataset, "_annotation_audit.tsv"))
fwrite(mapped$row_mapping, proc_path(paste0(dataset, "_Ensembl_mapping.tsv.gz")), sep = "\t", quote = FALSE, na = "NA")

keep <- rowSums(edgeR::cpm(counts) >= 1) >= 5L
filter_audit <- data.table(
  dataset = dataset,
  input_gene_symbols = nrow(counts),
  passed_cpm_filter = sum(keep),
  removed_by_cpm_filter = sum(!keep),
  rule = "CPM >= 1 in at least 5 of 18 samples"
)
write_tsv(filter_audit, paste0(dataset, "_expression_filter_audit.tsv"))
counts_f <- counts[keep, , drop = FALSE]

coldata <- data.frame(
  sample_key = meta$sample_key,
  condition = factor(meta$condition, levels = c("Control", "SD")),
  batch = factor(meta$batch),
  row.names = meta$sample_key
)
design <- model.matrix(~batch + condition, data = coldata)
stopifnot(qr(design)$rank == ncol(design))

message("[", dataset, "] fitting DESeq2 model ~ batch + condition")
dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = coldata, design = ~batch + condition)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "SD", "Control"), alpha = 0.05)
res_dt <- as.data.table(as.data.frame(res), keep.rownames = "symbol")
setnames(res_dt, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"),
         c("baseMean", "log2FC", "lfcSE", "statistic", "PValue", "FDR"))
res_dt <- gene_map[res_dt, on = "symbol"]
setcolorder(res_dt, c("symbol", "entrez_id", "baseMean", "log2FC", "lfcSE", "statistic", "PValue", "FDR"))
res_dt <- add_deg_status(res_dt)
setorder(res_dt, FDR, PValue)
write_tsv(res_dt, paste0(dataset, "_DEG_all.tsv"))

norm_counts <- counts(dds, normalized = TRUE)
vst_mat <- assay(vst(dds, blind = FALSE))
fwrite(data.table(symbol = rownames(norm_counts), as.data.table(norm_counts)),
       proc_path(paste0(dataset, "_normalized_counts.tsv.gz")), sep = "\t", quote = FALSE)
fwrite(data.table(symbol = rownames(vst_mat), as.data.table(vst_mat)),
       proc_path(paste0(dataset, "_VST_expression.tsv.gz")), sep = "\t", quote = FALSE)

meta_plot <- meta[, .(sample_key, condition, batch)]
qc <- sample_qc_metrics(vst_mat, meta_plot, dataset, "DESeq2 VST")
qc[, library_sum := colSums(counts_f)[sample_key]]
qc[, detected_features := colSums(counts_f > 0)[sample_key]]
write_tsv(qc, paste0(dataset, "_sample_QC.tsv"))
plot_library_metrics(qc, dataset, paste0("Step3_", dataset, "_library_QC.png"))
plot_pca(vst_mat, meta_plot, dataset, paste0("Step3_", dataset, "_PCA.png"))
plot_sample_correlation(vst_mat, meta_plot, dataset, paste0("Step3_", dataset, "_sample_correlation.png"))
plot_sample_dendrogram(vst_mat, meta_plot, dataset, paste0("Step3_", dataset, "_sample_clustering.png"))
plot_volcano(res_dt, dataset, paste0("Step3_", dataset, "_volcano.png"))
plot_deg_heatmap(vst_mat, res_dt, meta_plot, dataset, paste0("Step3_", dataset, "_top50_heatmap.png"))

summary_dt <- write_deg_summary(
  res_dt, dataset, nrow(res_dt), nrow(raw_counts), paste0(dataset, "_DEG_summary.tsv")
)
saveRDS(
  list(de = res_dt, vst = vst_mat, normalized_counts = norm_counts, metadata = meta_plot,
       annotation_audit = mapped$audit, expression_filter = filter_audit),
  proc_path(paste0(dataset, "_bulk_analysis.rds")), compress = "xz"
)
write_session_snapshot(paste0(dataset, "_sessionInfo.txt"))
message("[", dataset, "] complete: ", summary_dt$total_deg, " DEGs (",
        summary_dt$upregulated, " up, ", summary_dt$downregulated, " down)")
