#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(RobustRankAggreg)
  library(patchwork)
})

datasets <- c("GSE166831", "GSE33302", "GSE211088")
baseline_meta <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))

read_baseline <- function(dataset) {
  x <- fread(tab_path(paste0(dataset, "_DEG_all.tsv")))
  if ("statistic" %in% names(x)) x[, rank_stat := statistic]
  if ("statistic_t" %in% names(x)) x[, rank_stat := statistic_t]
  if ("statistic_F" %in% names(x)) x[, rank_stat := sign(log2FC) * sqrt(pmax(statistic_F, 0))]
  x[!is.na(symbol) & !is.na(rank_stat) & is.finite(rank_stat)]
}

flagged_samples <- rbindlist(lapply(datasets, function(dataset) {
  q <- fread(tab_path(paste0(dataset, "_sample_QC.tsv")))
  q[any_outlier_flag == TRUE, .(dataset, sample_key, condition, batch,
                                flag_rule = "internal 3-MAD sample-QC heuristic")]
}), fill = TRUE)
write_tsv(flagged_samples, "Step4_outlier_sensitivity_excluded_samples.tsv")

message("[outlier sensitivity] refitting GSE166831 after removing flagged SD1 and SD4")
meta166 <- read_sample_contract("GSE166831")
meta166 <- meta166[grepl("integer", assay, ignore.case = TRUE)]
raw166 <- fread(file.path(project_root, "data", "raw", "GSE166831_counts_all.csv.gz"))
setnames(raw166, 1L, "gene_id")
sample_cols166 <- meta166$sample_key
counts166 <- as.matrix(raw166[, ..sample_cols166])
rownames(counts166) <- raw166$gene_id
storage.mode(counts166) <- "integer"
mapped166 <- map_mouse_ensembl_counts(counts166, raw166$gene_id)
counts166 <- mapped166$counts
storage.mode(counts166) <- "integer"
keep166 <- rowSums(edgeR::cpm(counts166) >= 1) >= 5L
counts166 <- counts166[keep166, , drop = FALSE]
drop166 <- flagged_samples[dataset == "GSE166831", sample_key]
meta166 <- meta166[!sample_key %in% drop166]
counts166 <- counts166[, meta166$sample_key, drop = FALSE]
cd166 <- data.frame(
  condition = factor(meta166$condition, levels = c("Control", "SD")),
  batch = factor(meta166$batch), row.names = meta166$sample_key
)
stopifnot(qr(model.matrix(~batch + condition, cd166))$rank == 3L)
dds166 <- DESeqDataSetFromMatrix(counts166, cd166, ~batch + condition)
dds166 <- DESeq(dds166, quiet = TRUE)
r166 <- results(dds166, contrast = c("condition", "SD", "Control"), alpha = 0.05)
sens166 <- as.data.table(as.data.frame(r166), keep.rownames = "symbol")
setnames(sens166, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"),
         c("baseMean", "log2FC", "lfcSE", "rank_stat", "PValue", "FDR"))
sens166 <- sens166[!is.na(rank_stat) & is.finite(rank_stat)]

message("[outlier sensitivity] refitting GSE33302 after removing flagged GSM824682")
b333 <- readRDS(proc_path("GSE33302_bulk_analysis.rds"))
expr333 <- b333$expression
meta333 <- as.data.table(b333$metadata)
drop333 <- flagged_samples[dataset == "GSE33302", sample_key]
meta333 <- meta333[!sample_key %in% drop333]
expr333 <- expr333[, meta333$sample_key, drop = FALSE]
condition333 <- factor(meta333$condition, levels = c("Control", "SD"))
design333 <- model.matrix(~0 + condition333)
colnames(design333) <- levels(condition333)
fit333 <- lmFit(expr333, design333)
fit333 <- contrasts.fit(fit333, makeContrasts(SD_vs_Control = SD - Control, levels = design333))
fit333 <- eBayes(fit333, trend = TRUE, robust = TRUE)
tt333 <- topTable(fit333, coef = "SD_vs_Control", number = Inf, sort.by = "none")
sens333 <- as.data.table(tt333, keep.rownames = "symbol")
setnames(sens333, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
         c("log2FC", "AveExpr", "rank_stat", "PValue", "FDR", "log_odds"))
sens333 <- sens333[!is.na(rank_stat) & is.finite(rank_stat)]

sens_de <- list(
  GSE166831 = sens166[, .(symbol, log2FC, PValue, FDR, rank_stat)],
  GSE33302 = sens333[, .(symbol, log2FC, PValue, FDR, rank_stat)],
  GSE211088 = read_baseline("GSE211088")[, .(symbol, log2FC, PValue, FDR, rank_stat)]
)
write_tsv(sens_de$GSE166831, "Step4_GSE166831_outlier_excluded_DEG.tsv")
write_tsv(sens_de$GSE33302, "Step4_GSE33302_outlier_excluded_DEG.tsv")

rra_one <- function(de_list, decreasing = TRUE) {
  glist <- lapply(de_list, function(x) x[order(rank_stat, decreasing = decreasing), symbol])
  out <- as.data.table(RobustRankAggreg::aggregateRanks(glist = glist, method = "RRA"))
  setnames(out, c("Name", "Score"), c("symbol", "PValue"))
  out[, FDR := p.adjust(PValue, method = "BH")]
  out[]
}

up <- rra_one(sens_de, TRUE)
down <- rra_one(sens_de, FALSE)
setnames(up, c("PValue", "FDR"), c("up_PValue", "up_FDR"))
setnames(down, c("PValue", "FDR"), c("down_PValue", "down_FDR"))
sens_meta <- merge(up, down, by = "symbol", all = TRUE)

lfcs <- lapply(names(sens_de), function(d) {
  z <- sens_de[[d]][, .(symbol, log2FC)]
  setnames(z, "log2FC", paste0("log2FC_", d))
  z
})
sens_meta <- Reduce(function(a, b) merge(a, b, by = "symbol", all = TRUE), c(list(sens_meta), lfcs))
lfc_cols <- paste0("log2FC_", datasets)
sens_meta[, n_positive := rowSums(.SD > 0, na.rm = TRUE), .SDcols = lfc_cols]
sens_meta[, n_negative := rowSums(.SD < 0, na.rm = TRUE), .SDcols = lfc_cols]
sens_meta[, sensitivity_direction := fifelse(up_FDR < down_FDR, "Up",
                                             fifelse(down_FDR < up_FDR, "Down",
                                                     fifelse(n_positive >= n_negative, "Up", "Down")))]
sens_meta[, sensitivity_FDR := fifelse(sensitivity_direction == "Up", up_FDR, down_FDR)]
sens_meta[, same_direction_n := fifelse(sensitivity_direction == "Up", n_positive, n_negative)]
sens_meta[, sensitivity_significant := !is.na(sensitivity_FDR) & sensitivity_FDR < 0.05 & same_direction_n >= 2L]
write_tsv(sens_meta, "Step4_outlier_excluded_RRA_meta_all_genes.tsv")

dataset_metrics <- rbindlist(lapply(c("GSE166831", "GSE33302"), function(d) {
  b <- read_baseline(d)[, .(symbol, baseline_log2FC = log2FC, baseline_FDR = FDR)]
  s <- sens_de[[d]][, .(symbol, sensitivity_log2FC = log2FC, sensitivity_FDR = FDR)]
  z <- merge(b, s, by = "symbol")
  data.table(
    dataset = d,
    flagged_samples_removed = paste(flagged_samples[dataset == d, sample_key], collapse = ";"),
    n_flagged = flagged_samples[dataset == d, .N],
    n_shared_genes = nrow(z),
    log2FC_Pearson = cor(z$baseline_log2FC, z$sensitivity_log2FC, use = "complete.obs", method = "pearson"),
    log2FC_Spearman = cor(z$baseline_log2FC, z$sensitivity_log2FC, use = "complete.obs", method = "spearman"),
    sign_concordance = mean(sign(z$baseline_log2FC) == sign(z$sensitivity_log2FC), na.rm = TRUE),
    baseline_DEG = sum(z$baseline_FDR < 0.05 & abs(z$baseline_log2FC) >= 0.25, na.rm = TRUE),
    sensitivity_DEG = sum(z$sensitivity_FDR < 0.05 & abs(z$sensitivity_log2FC) >= 0.25, na.rm = TRUE)
  )
}))
write_tsv(dataset_metrics, "Step4_outlier_influence_dataset_summary.tsv")

candidate_influence <- merge(
  baseline_meta[meta_significant == TRUE, .(symbol, baseline_direction = preferred_direction,
                                            baseline_meta_FDR = meta_FDR, baseline_same_direction_n = same_direction_n)],
  sens_meta[, .(symbol, sensitivity_direction, sensitivity_FDR, sensitivity_same_direction_n = same_direction_n,
                sensitivity_significant)], by = "symbol", all.x = TRUE
)
candidate_influence[, direction_preserved := baseline_direction == sensitivity_direction]
candidate_influence[, robust_to_flagged_sample_exclusion := sensitivity_significant & direction_preserved]
setorder(candidate_influence, -robust_to_flagged_sample_exclusion, sensitivity_FDR)
write_tsv(candidate_influence, "Step4_outlier_influence_Meta_gene_details.tsv")

meta_summary <- data.table(
  metric = c("baseline_meta_significant", "outlier_excluded_meta_significant",
             "baseline_genes_retained_same_direction", "baseline_genes_not_retained",
             "baseline_retention_fraction"),
  value = c(
    nrow(candidate_influence), sum(sens_meta$sensitivity_significant, na.rm = TRUE),
    sum(candidate_influence$robust_to_flagged_sample_exclusion, na.rm = TRUE),
    sum(!candidate_influence$robust_to_flagged_sample_exclusion, na.rm = TRUE),
    mean(candidate_influence$robust_to_flagged_sample_exclusion, na.rm = TRUE)
  )
)
write_tsv(meta_summary, "Step4_outlier_influence_Meta_summary.tsv")

scatter_plots <- lapply(c("GSE166831", "GSE33302"), function(d) {
  b <- read_baseline(d)[, .(symbol, baseline = log2FC)]
  s <- sens_de[[d]][, .(symbol, sensitivity = log2FC)]
  z <- merge(b, s, by = "symbol")
  rho <- cor(z$baseline, z$sensitivity, method = "spearman", use = "complete.obs")
  ggplot(z, aes(baseline, sensitivity)) +
    geom_point(size = 0.55, alpha = 0.25, color = "#2563EB") +
    geom_abline(slope = 1, intercept = 0, linetype = 2, color = "#991B1B") +
    labs(title = d, subtitle = sprintf("Spearman rho = %.3f", rho),
         x = "Baseline log2FC", y = "Outlier-excluded log2FC") +
    theme_bw(base_size = 10)
})
save_gg(scatter_plots[[1]] + scatter_plots[[2]] +
          plot_annotation(title = "Influence of internally flagged samples on bulk effect estimates"),
        "Step4_bulk_outlier_influence_log2FC.png", 10.5, 4.8)

write_session_snapshot("Step4_bulk_outlier_sensitivity_sessionInfo.txt")
message("Outlier sensitivity complete: retained ",
        sum(candidate_influence$robust_to_flagged_sample_exclusion), "/",
        nrow(candidate_influence), " baseline Meta-significant genes in the same direction")
