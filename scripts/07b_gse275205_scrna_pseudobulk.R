#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(edgeR)
  library(fgsea)
})

seu <- readRDS(proc_path("GSE275205_scRNA_annotated_seurat.rds"))
counts <- LayerData(seu, assay = "RNA", layer = "counts")
md <- as.data.table(seu@meta.data, keep.rownames = "cell_id")
stopifnot(identical(colnames(counts), md$cell_id))
md[, group := paste(condition, intervention, sep = "_")]
md[, pb_group := paste(sample_key, cell_type, sep = "||")]
pb_levels <- sort(unique(md$pb_group))
membership <- sparseMatrix(i = seq_len(nrow(md)), j = match(md$pb_group, pb_levels), x = 1,
                           dims = c(nrow(md), length(pb_levels)), dimnames = list(md$cell_id, pb_levels))
pb_counts <- as(counts %*% membership, "dgCMatrix")
pb_meta <- unique(md[, .(pb_group, sample_key, condition, intervention, cohort, group, cell_type)])
cell_n <- md[, .(cell_count = .N), by = .(pb_group, sample_key, condition, intervention, cohort, group, cell_type)]
pb_meta <- merge(pb_meta, cell_n, by = c("pb_group", "sample_key", "condition", "intervention", "cohort", "group", "cell_type"))
pb_meta <- pb_meta[match(colnames(pb_counts), pb_group)]
write_tsv(pb_meta, "GSE275205_pseudobulk_pool_inventory.tsv")

run_pair <- function(ct, treated, reference, contrast_name) {
  info <- pb_meta[cell_type == ct & group %in% c(treated, reference) & cell_count >= 20]
  counts_by_group <- info[, uniqueN(sample_key), by = group]
  if (!all(c(treated, reference) %in% counts_by_group$group) || any(counts_by_group[group %in% c(treated, reference), V1] < 2L)) return(NULL)
  mat <- as.matrix(pb_counts[, info$pb_group, drop = FALSE])
  colnames(mat) <- info$sample_key
  trt <- factor(info$group, levels = c(reference, treated))
  cohort <- factor(info$cohort)
  design <- model.matrix(~cohort + trt)
  if (qr(design)$rank < ncol(design)) return(NULL)
  y <- DGEList(mat)
  keep <- filterByExpr(y, design = design)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = ncol(design))
  dt <- as.data.table(topTags(test, n = Inf, sort.by = "none")$table, keep.rownames = "symbol")
  setnames(dt, c("logFC", "logCPM", "F", "PValue", "FDR"), c("log2FC", "logCPM", "statistic_F", "PValue", "FDR"))
  dt <- add_deg_status(dt)
  dt[, `:=`(cell_type = ct, contrast = contrast_name, treated = treated, reference = reference,
            pools_treated = 2L, pools_reference = 2L, cohort_blocked = TRUE,
            inference_limit = "Auxiliary only: two independent pooled libraries per group; each pool contains hippocampi from three mice")]
  dt
}

run_interaction <- function(ct) {
  info <- pb_meta[cell_type == ct & cell_count >= 20]
  n_group <- info[, uniqueN(sample_key), by = group]
  needed <- c("Control_Vehicle", "Stress_Vehicle", "Control_PLX", "Stress_PLX")
  if (!all(needed %in% n_group$group) || any(n_group[group %in% needed, V1] < 2L)) return(NULL)
  mat <- as.matrix(pb_counts[, info$pb_group, drop = FALSE])
  group <- factor(info$group, levels = needed)
  cohort <- factor(info$cohort)
  design <- model.matrix(~0 + group + cohort)
  if (qr(design)$rank < ncol(design)) return(NULL)
  colnames(design) <- make.names(colnames(design))
  contrast <- makeContrasts(
    Interaction_PLX_by_Stress = (groupStress_PLX - groupControl_PLX) - (groupStress_Vehicle - groupControl_Vehicle),
    levels = design
  )
  y <- DGEList(mat)
  keep <- filterByExpr(y, design = design)
  y <- calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- estimateDisp(y, design, robust = TRUE)
  fit <- glmQLFit(y, design, robust = TRUE)
  test <- glmQLFTest(fit, contrast = contrast)
  dt <- as.data.table(topTags(test, n = Inf, sort.by = "none")$table, keep.rownames = "symbol")
  setnames(dt, c("logFC", "logCPM", "F", "PValue", "FDR"), c("log2FC", "logCPM", "statistic_F", "PValue", "FDR"))
  dt <- add_deg_status(dt)
  dt[, `:=`(cell_type = ct, contrast = "Interaction_PLX_by_Stress", treated = "difference-in-differences", reference = "NA",
            pools_treated = 4L, pools_reference = 4L, cohort_blocked = TRUE,
            inference_limit = "Auxiliary only: two independent pooled libraries per factorial cell; each pool contains hippocampi from three mice")]
  dt
}

comparisons <- list(
  Vehicle_Stress = c("Stress_Vehicle", "Control_Vehicle"),
  PLX_Stress = c("Stress_PLX", "Control_PLX"),
  PLX_in_Stress = c("Stress_PLX", "Stress_Vehicle"),
  PLX_in_Control = c("Control_PLX", "Control_Vehicle")
)
de_list <- list()
testability <- list()
for (ct in sort(unique(pb_meta$cell_type))) {
  for (cn in names(comparisons)) {
    z <- run_pair(ct, comparisons[[cn]][1], comparisons[[cn]][2], cn)
    testability[[paste(ct, cn)]] <- data.table(cell_type = ct, contrast = cn, tested = !is.null(z))
    if (!is.null(z)) de_list[[paste(ct, cn)]] <- z
  }
  z <- run_interaction(ct)
  testability[[paste(ct, "Interaction")]] <- data.table(cell_type = ct, contrast = "Interaction_PLX_by_Stress", tested = !is.null(z))
  if (!is.null(z)) de_list[[paste(ct, "Interaction")]] <- z
}
de_all <- rbindlist(de_list, fill = TRUE)
setorder(de_all, cell_type, contrast, FDR, PValue)
write_tsv(de_all, "GSE275205_pseudobulk_all_contrasts_DEG.tsv")
write_tsv(rbindlist(testability), "GSE275205_pseudobulk_testability.tsv")
for (nm in unique(de_all[, paste(cell_type, contrast, sep = "__")])) {
  parts <- strsplit(nm, "__", fixed = TRUE)[[1]]
  write_tsv(de_all[cell_type == parts[1] & contrast == parts[2]],
            paste0("GSE275205_pseudobulk_", gsub("[^A-Za-z0-9]+", "_", parts[1]), "_", parts[2], "_DEG.tsv"))
}

meta_sd <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))[meta_significant == TRUE]
vehicle <- merge(de_all[contrast == "Vehicle_Stress"], meta_sd[, .(symbol, preferred_direction, meta_FDR)], by = "symbol")
vehicle[, direction_concordant := sign(log2FC) == fifelse(preferred_direction == "Up", 1, -1)]
stress_support <- vehicle[, .(
  GSE275205_stress_FDR_support = any(direction_concordant & FDR < 0.05 & abs(log2FC) >= 0.25, na.rm = TRUE),
  GSE275205_stress_nominal_support = any(direction_concordant & PValue < 0.05, na.rm = TRUE),
  stress_supporting_celltypes_FDR = paste(sort(cell_type[direction_concordant & FDR < 0.05 & abs(log2FC) >= 0.25]), collapse = ";"),
  stress_supporting_celltypes_nominal = paste(sort(cell_type[direction_concordant & PValue < 0.05]), collapse = ";")
), by = symbol]

interaction <- de_all[contrast == "Interaction_PLX_by_Stress", .(symbol, cell_type, interaction_log2FC = log2FC, interaction_PValue = PValue, interaction_FDR = FDR)]
reversal <- merge(vehicle[, .(symbol, cell_type, vehicle_stress_log2FC = log2FC, vehicle_stress_PValue = PValue)], interaction,
                  by = c("symbol", "cell_type"), all.x = TRUE)
reversal[, interaction_opposes_stress := !is.na(interaction_log2FC) & sign(interaction_log2FC) == -sign(vehicle_stress_log2FC)]
reversal_summary <- reversal[, .(
  PLX_reversal_FDR_support = any(interaction_opposes_stress & interaction_FDR < 0.05, na.rm = TRUE),
  PLX_reversal_nominal_support = any(interaction_opposes_stress & interaction_PValue < 0.05, na.rm = TRUE),
  PLX_reversal_celltypes_FDR = paste(sort(cell_type[interaction_opposes_stress & interaction_FDR < 0.05]), collapse = ";"),
  PLX_reversal_celltypes_nominal = paste(sort(cell_type[interaction_opposes_stress & interaction_PValue < 0.05]), collapse = ";")
), by = symbol]
gse275_evidence <- Reduce(function(a, b) merge(a, b, by = "symbol", all.x = TRUE), list(meta_sd, stress_support, reversal_summary))
for (cc in c("GSE275205_stress_FDR_support", "GSE275205_stress_nominal_support", "PLX_reversal_FDR_support", "PLX_reversal_nominal_support")) {
  gse275_evidence[is.na(get(cc)), (cc) := FALSE]
}
write_tsv(gse275_evidence, "Step7_SD_meta_gene_GSE275205_evidence.tsv")
write_tsv(reversal, "GSE275205_candidate_PLX_interaction_details.tsv")

sd_sets <- list(SD_Meta_Up = meta_sd[preferred_direction == "Up", symbol], SD_Meta_Down = meta_sd[preferred_direction == "Down", symbol])
gsea_list <- list()
for (ct in unique(vehicle$cell_type)) {
  z <- de_all[cell_type == ct & contrast == "Vehicle_Stress"]
  ranks <- sign(z$log2FC) * sqrt(pmax(z$statistic_F, 0)); names(ranks) <- z$symbol
  ranks <- sort(ranks[is.finite(ranks)], decreasing = TRUE)
  set.seed(2026)
  fg <- as.data.table(fgseaMultilevel(sd_sets, ranks, minSize = 10, maxSize = 500, eps = 0, nproc = 1))
  fg[, cell_type := ct]
  gsea_list[[ct]] <- fg
}
gsea <- rbindlist(gsea_list, fill = TRUE)
if (nrow(gsea)) gsea[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))]
write_tsv(gsea, "GSE275205_Vehicle_Stress_SD_Meta_gene_set_GSEA.tsv")

composition <- md[, .N, by = .(sample_key, condition, intervention, cohort, group, cell_type)]
composition[, total := sum(N), by = sample_key]
composition[, proportion := N / total]
write_tsv(composition, "GSE275205_celltype_composition_by_pool.tsv")
micro_comp <- composition[cell_type == "Microglia"]
write_tsv(micro_comp, "GSE275205_microglia_composition_by_pool.tsv")
p_comp <- ggplot(composition, aes(sample_key, proportion, fill = cell_type)) + geom_col() +
  facet_grid(~group, scales = "free_x", space = "free_x") + scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "GSE275205: pooled-library cell-class composition", x = NULL, y = "Captured-cell proportion", fill = "Cell class") +
  theme_bw(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(face = "bold"))
save_gg(p_comp, "Step7_GSE275205_celltype_composition.png", 13, 6.5)
p_micro <- ggplot(micro_comp, aes(group, proportion, color = factor(cohort), group = cohort)) +
  geom_point(size = 3) + geom_line() + scale_y_continuous(labels = scales::percent_format()) +
  labs(title = "GSE275205: captured microglial proportion", subtitle = "Descriptive only; each point is one pooled library (3 mice)",
       x = NULL, y = "Microglial proportion", color = "Cohort") + theme_bw(base_size = 10) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.title = element_text(face = "bold"))
save_gg(p_micro, "Step7_GSE275205_microglia_PLX_composition.png", 8, 5.5)

saveRDS(list(de = de_all, evidence = gse275_evidence, gsea = gsea, composition = composition,
             pseudobulk_counts = pb_counts, pseudobulk_metadata = pb_meta),
        proc_path("GSE275205_pseudobulk_results.rds"), compress = "xz")
write_session_snapshot("GSE275205_pseudobulk_sessionInfo.txt")
message("GSE275205 pseudobulk complete: ", nrow(de_all), " tested gene-contrast rows; auxiliary n=2 pooled libraries/group")

