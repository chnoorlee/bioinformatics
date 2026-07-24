#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(edgeR)
  library(fgsea)
  library(pheatmap)
})

dataset <- "GSE211088"
seu_file <- proc_path("GSE211088_snRNA_annotated_seurat.rds")
if (!file.exists(seu_file)) stop("Run scripts/06b_gse211088_snrna_qc_cluster_annotation.R first")
seu <- readRDS(seu_file)
counts <- LayerData(seu, assay = "RNA", layer = "counts")
md <- as.data.table(seu@meta.data, keep.rownames = "cell_id")
stopifnot(identical(colnames(counts), md$cell_id))

md[, pseudobulk_group := paste(sample_key, cell_type, sep = "||")]
group_levels <- sort(unique(md$pseudobulk_group))
membership <- sparseMatrix(
  i = seq_len(nrow(md)), j = match(md$pseudobulk_group, group_levels), x = 1,
  dims = c(nrow(md), length(group_levels)), dimnames = list(md$cell_id, group_levels)
)
pb_counts <- counts %*% membership
pb_counts <- as(pb_counts, "dgCMatrix")
pb_meta <- unique(md[, .(pseudobulk_group, sample_key, condition, cell_type)])
pb_meta[, group_order := match(pseudobulk_group, group_levels)]
setorder(pb_meta, group_order)
stopifnot(identical(pb_meta$pseudobulk_group, colnames(pb_counts)))
cell_n <- md[, .N, by = .(pseudobulk_group, sample_key, condition, cell_type)]
pb_meta <- merge(pb_meta, cell_n, by = c("pseudobulk_group", "sample_key", "condition", "cell_type"), sort = FALSE)
pb_meta <- pb_meta[match(colnames(pb_counts), pseudobulk_group)]
setnames(pb_meta, "N", "cell_count")
write_tsv(pb_meta, "GSE211088_snRNA_pseudobulk_unit_inventory.tsv")

meta_sd <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))[meta_significant == TRUE]
sd_sets <- list(
  SD_Meta_Up = meta_sd[preferred_direction == "Up", symbol],
  SD_Meta_Down = meta_sd[preferred_direction == "Down", symbol]
)

all_de <- list()
status_rows <- list()
gsea_rows <- list()
logcpm_profiles <- list()
for (ct in sort(unique(pb_meta$cell_type))) {
  info <- pb_meta[cell_type == ct & cell_count >= 20]
  condition_n <- info[, uniqueN(sample_key), by = condition]
  n_control <- if (any(condition_n$condition == "Control")) condition_n[condition == "Control", V1][1] else 0L
  n_sd <- if (any(condition_n$condition == "SD")) condition_n[condition == "SD", V1][1] else 0L
  status <- data.table(
    cell_type = ct, total_pseudobulk_units = nrow(pb_meta[cell_type == ct]),
    eligible_units_min20_cells = nrow(info), control_units = n_control, sd_units = n_sd,
    tested = n_control >= 2L & n_sd >= 2L,
    exclusion_reason = ifelse(n_control >= 2L & n_sd >= 2L, NA_character_, "Fewer than two biological samples per group after >=20-cell rule")
  )
  status_rows[[ct]] <- status
  if (!status$tested) next
  mat <- as.matrix(pb_counts[, info$pseudobulk_group, drop = FALSE])
  colnames(mat) <- info$sample_key
  group <- factor(info$condition, levels = c("Control", "SD"))
  y <- DGEList(counts = mat, group = group)
  keep <- filterByExpr(y, group = group)
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- calcNormFactors(y)
  design <- model.matrix(~group)
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  qlf <- glmQLFTest(fit, coef = "groupSD")
  tt <- as.data.table(topTags(qlf, n = Inf, sort.by = "none")$table, keep.rownames = "symbol")
  setnames(tt, c("logFC", "logCPM", "F", "PValue", "FDR"),
           c("log2FC", "logCPM", "statistic_F", "PValue", "FDR"))
  tt <- add_deg_status(tt)
  tt[, `:=`(cell_type = ct, control_units = n_control, sd_units = n_sd,
            min_cells_per_unit = min(info$cell_count), statistical_unit = "animal-level pseudobulk")]
  setorder(tt, FDR, PValue)
  all_de[[ct]] <- tt
  write_tsv(tt, paste0("GSE211088_snRNA_pseudobulk_", gsub("[^A-Za-z0-9]+", "_", ct), "_DEG_all.tsv"))
  logcpm <- cpm(y, log = TRUE, prior.count = 2)
  logcpm_profiles[[ct]] <- logcpm

  ranks <- sign(tt$log2FC) * sqrt(pmax(tt$statistic_F, 0))
  names(ranks) <- tt$symbol
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  set.seed(2026)
  fg <- as.data.table(fgseaMultilevel(sd_sets, ranks, minSize = 10, maxSize = 500, eps = 0, nproc = 1))
  fg[, cell_type := ct]
  gsea_rows[[ct]] <- fg
}

pb_status <- rbindlist(status_rows, fill = TRUE)
write_tsv(pb_status, "GSE211088_snRNA_pseudobulk_testability.tsv")
pb_de <- rbindlist(all_de, fill = TRUE)
write_tsv(pb_de, "GSE211088_snRNA_pseudobulk_all_celltypes_DEG.tsv")
pb_gsea <- rbindlist(gsea_rows, fill = TRUE)
if (nrow(pb_gsea)) pb_gsea[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))]
write_tsv(pb_gsea, "GSE211088_snRNA_pseudobulk_SD_Meta_gene_set_GSEA.tsv")

# Expression localization uses sample-level pseudobulk logCPM, not cell-level hypothesis tests.
localization <- rbindlist(lapply(names(logcpm_profiles), function(ct) {
  z <- logcpm_profiles[[ct]]
  data.table(symbol = rownames(z), cell_type = ct,
             mean_logCPM = rowMeans(z), median_logCPM = apply(z, 1, median),
             expressing_samples = rowSums(z > 0))
}))
write_tsv(localization, "GSE211088_snRNA_gene_localization_by_celltype.tsv")
meta_localization <- localization[symbol %in% meta_sd$symbol]
primary_type <- meta_localization[order(symbol, -mean_logCPM), .SD[1], by = symbol]
setnames(primary_type, c("cell_type", "mean_logCPM", "median_logCPM", "expressing_samples"),
         c("primary_cell_type", "primary_mean_logCPM", "primary_median_logCPM", "primary_expressing_samples"))

de_support <- merge(pb_de[, .(symbol, cell_type, log2FC, PValue, FDR, significant)],
                    meta_sd[, .(symbol, preferred_direction, meta_FDR)], by = "symbol")
de_support[, direction_concordant := sign(log2FC) == fifelse(preferred_direction == "Up", 1, -1)]
support_summary <- de_support[, .(
  snRNA_FDR_support = any(direction_concordant & FDR < 0.05 & abs(log2FC) >= 0.25, na.rm = TRUE),
  snRNA_nominal_support = any(direction_concordant & PValue < 0.05, na.rm = TRUE),
  supporting_celltypes_FDR = paste(sort(cell_type[direction_concordant & FDR < 0.05 & abs(log2FC) >= 0.25]), collapse = ";"),
  supporting_celltypes_nominal = paste(sort(cell_type[direction_concordant & PValue < 0.05]), collapse = ";")
), by = symbol]
snrna_evidence <- Reduce(function(a, b) merge(a, b, by = "symbol", all.x = TRUE),
                         list(meta_sd, primary_type, support_summary))
snrna_evidence[is.na(snRNA_FDR_support), snRNA_FDR_support := FALSE]
snrna_evidence[is.na(snRNA_nominal_support), snRNA_nominal_support := FALSE]
write_tsv(snrna_evidence, "Step6_SD_meta_gene_snRNA_evidence.tsv")

# Sample-level cell composition summary and exploratory two-group comparison.
composition <- md[, .N, by = .(sample_key, condition, cell_type)]
composition[, total := sum(N), by = sample_key]
composition[, proportion := N / total]
write_tsv(composition, "GSE211088_snRNA_celltype_composition_by_sample.tsv")
composition_test <- composition[, {
  x <- proportion[condition == "SD"]
  y <- proportion[condition == "Control"]
  data.table(mean_SD = mean(x), mean_Control = mean(y), difference = mean(x) - mean(y),
             PValue = if (length(x) >= 2L && length(y) >= 2L) t.test(x, y)$p.value else NA_real_)
}, by = cell_type]
composition_test[, FDR := p.adjust(PValue, method = "BH")]
write_tsv(composition_test, "GSE211088_snRNA_celltype_composition_exploratory.tsv")

p_comp <- ggplot(composition, aes(sample_key, proportion, fill = cell_type)) +
  geom_col() + facet_grid(~condition, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "GSE211088 snRNA-seq: sample-level cell-class composition", x = NULL, y = "Proportion", fill = "Cell class") +
  theme_bw(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(face = "bold"))
save_gg(p_comp, "Step6_GSE211088_snRNA_celltype_composition.png", 11, 6.5)

gsea_plot <- pb_gsea[order(padj, -abs(NES))]
if (nrow(gsea_plot)) {
  p_gsea <- ggplot(gsea_plot, aes(NES, reorder(pathway, NES), size = -log10(pmax(padj, 1e-300)), color = NES)) +
    geom_point() + facet_wrap(~cell_type, scales = "free_y") +
    scale_color_gradient2(low = "#2B6CB0", mid = "white", high = "#C53030", midpoint = 0) +
    labs(title = "Sample-level pseudobulk GSEA of SD Meta gene sets", x = "NES", y = NULL,
         size = expression(-log[10]("BH-FDR")), color = "NES") + theme_bw(base_size = 8) +
    theme(plot.title = element_text(face = "bold"))
  save_gg(p_gsea, "Step6_GSE211088_snRNA_pseudobulk_Meta_GSEA.png", 11, 7)
}

saveRDS(
  list(pseudobulk_counts = pb_counts, pseudobulk_metadata = pb_meta, de = pb_de,
       gsea = pb_gsea, localization = localization, snrna_evidence = snrna_evidence,
       composition = composition),
  proc_path("GSE211088_snRNA_pseudobulk_results.rds"), compress = "xz"
)
write_session_snapshot("GSE211088_snRNA_pseudobulk_sessionInfo.txt")
message("GSE211088 snRNA pseudobulk complete: ", sum(pb_status$tested), " cell classes tested; ",
        sum(pb_de$significant, na.rm = TRUE), " cell-class-specific DE rows")
