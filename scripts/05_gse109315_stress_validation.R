#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(limma)
  library(fgsea)
  library(digest)
  library(pheatmap)
  library(patchwork)
})

dataset <- "GSE109315"
meta_all <- read_sample_contract(dataset)
stopifnot(nrow(meta_all[brain_region == "mPFC" & strain == "C57BL/6Crl"]) == 18L)
stopifnot(nrow(meta_all[brain_region == "vHPC" & strain == "C57BL/6Crl"]) == 17L)
stopifnot(nrow(meta_all[brain_region == "vHPC" & strain == "DBA/2Crl"]) == 11L)

# Freeze the validation interpretation before fitting GSE109315.
stress_contract <- data.table(
  rule = c(
    "primary_stratum", "primary_contrasts", "strict_susceptibility_support",
    "suggestive_susceptibility_support", "direction_only_support",
    "vhpc_inference", "multiple_testing"
  ),
  value = c(
    "C57BL/6Crl mPFC, 6 control + 6 resilient + 6 susceptible",
    "susceptible-control; susceptible-resilient; resilient-control",
    "Both susceptible contrasts are Meta-concordant, BH-FDR<0.05 and |log2FC|>=0.25; resilient-control effect is closer to zero than susceptible-control",
    "Both susceptible contrasts are Meta-concordant and nominal P<0.05; resilient-control effect is closer to zero; not called FDR-significant",
    "Both susceptible contrasts are Meta-concordant and resilient-control is closer to zero, without nominal significance",
    "C57BL/6Crl and DBA/2Crl analyzed separately; direction/effect support only, not required to reach FDR",
    "BH within each transcriptome-wide contrast; BH across the two predefined Meta gene sets in GSEA"
  )
)
contract_file <- file.path(project_root, "config", "stress_validation_contract_frozen.tsv")
contract_hash_file <- paste0(contract_file, ".sha256")
if (!file.exists(contract_file)) {
  fwrite(stress_contract, contract_file, sep = "\t", quote = FALSE)
  writeLines(digest(file = contract_file, algo = "sha256"), contract_hash_file)
} else {
  old <- fread(contract_file)
  if (!identical(old, stress_contract)) stop("Frozen stress validation contract differs from current script")
  expected_hash <- readLines(contract_hash_file, warn = FALSE)[1]
  if (!identical(digest(file = contract_file, algo = "sha256"), expected_hash)) stop("Frozen stress validation contract hash mismatch")
}

read_logcpm <- function(filename) {
  x <- fread(file.path(project_root, "data", "raw", filename))
  setnames(x, 1L, "gene_id")
  cols <- names(x)[-1L]
  mat <- as.matrix(x[, ..cols])
  rownames(mat) <- x$gene_id
  storage.mode(mat) <- "numeric"
  if (any(!is.finite(mat))) stop(filename, " contains non-finite expression values")
  mapped <- map_mouse_ensembl_expression(mat, x$gene_id)
  list(mapped = mapped, all_columns = cols)
}

message("[", dataset, "] loading author TMM/voom logCPM matrices (already ComBat-adjusted)")
mpfc_obj <- read_logcpm("GSE109315_mPFC_counts_logCPM.txt.gz")
vhpc_obj <- read_logcpm("GSE109315_vHPC_counts_logCPM.txt.gz")
write_tsv(mpfc_obj$mapped$audit[, `:=`(dataset = dataset, region = "mPFC")], "GSE109315_mPFC_annotation_audit.tsv")
write_tsv(vhpc_obj$mapped$audit[, `:=`(dataset = dataset, region = "vHPC")], "GSE109315_vHPC_annotation_audit.tsv")

fit_limma_stratum <- function(expr_all, meta, label, contrast_strings, role) {
  assert_identical_set(meta$sample_key, colnames(expr_all), paste0(label, " sample contract versus source matrix"))
  meta <- meta[match(colnames(expr_all), sample_key)]
  condition <- factor(meta$condition, levels = unique(c("control", "resilient", "susceptible")[c("control", "resilient", "susceptible") %in% meta$condition]))
  design <- model.matrix(~0 + condition)
  colnames(design) <- levels(condition)
  stopifnot(qr(design)$rank == ncol(design))
  cm <- makeContrasts(contrasts = contrast_strings, levels = design)
  fit <- eBayes(contrasts.fit(lmFit(expr_all, design), cm), trend = TRUE, robust = TRUE)
  gene_map <- if (grepl("mPFC", label)) mpfc_obj$mapped$mapping else vhpc_obj$mapped$mapping
  setkey(gene_map, symbol)
  results <- list()
  for (coef_name in colnames(cm)) {
    tt <- topTable(fit, coef = coef_name, number = Inf, sort.by = "none")
    dt <- as.data.table(tt, keep.rownames = "symbol")
    setnames(dt, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
             c("log2FC", "AveExpr", "statistic_t", "PValue", "FDR", "log_odds"))
    dt <- gene_map[dt, on = "symbol"]
    dt <- add_deg_status(dt)
    dt[, `:=`(dataset = dataset, stratum = label, contrast = coef_name, inference_role = role)]
    setorder(dt, FDR, PValue)
    write_tsv(dt, paste0("GSE109315_", label, "_", coef_name, "_DEG_all.tsv"))
    write_deg_summary(dt, paste0(dataset, "_", label, "_", coef_name), nrow(dt), nrow(expr_all),
                      paste0("GSE109315_", label, "_", coef_name, "_DEG_summary.tsv"))
    plot_volcano(dt, paste0(dataset, " ", label, " ", gsub("_", " ", coef_name)),
                 paste0("Step5_GSE109315_", label, "_", coef_name, "_volcano.png"))
    results[[coef_name]] <- dt
  }
  meta_plot <- meta[, .(sample_key, condition, batch)]
  qc <- sample_qc_metrics(expr_all, meta_plot, paste0(dataset, "_", label), "Author TMM/voom logCPM, ComBat-adjusted")
  write_tsv(qc, paste0("GSE109315_", label, "_sample_QC.tsv"))
  plot_pca(expr_all, meta_plot, paste0(dataset, " ", label), paste0("Step5_GSE109315_", label, "_PCA.png"))
  plot_sample_correlation(expr_all, meta_plot, paste0(dataset, " ", label), paste0("Step5_GSE109315_", label, "_sample_correlation.png"))
  list(results = results, expression = expr_all, metadata = meta, qc = qc, fit = fit)
}

mpfc_meta <- meta_all[brain_region == "mPFC" & strain == "C57BL/6Crl"]
mpfc_expr <- mpfc_obj$mapped$expression[, mpfc_meta$sample_key, drop = FALSE]
mpfc_fit <- fit_limma_stratum(
  mpfc_expr, mpfc_meta, "mPFC_C57",
  c("susceptible-control", "susceptible-resilient", "resilient-control"),
  "primary susceptibility validation"
)

vhpc_c57_meta <- meta_all[brain_region == "vHPC" & strain == "C57BL/6Crl"]
vhpc_c57_expr <- vhpc_obj$mapped$expression[, vhpc_c57_meta$sample_key, drop = FALSE]
vhpc_c57_fit <- fit_limma_stratum(
  vhpc_c57_expr, vhpc_c57_meta, "vHPC_C57",
  c("susceptible-control", "susceptible-resilient", "resilient-control"),
  "auxiliary direction/effect validation; susceptible n=3"
)

vhpc_dba_meta <- meta_all[brain_region == "vHPC" & strain == "DBA/2Crl"]
vhpc_dba_expr <- vhpc_obj$mapped$expression[, vhpc_dba_meta$sample_key, drop = FALSE]
vhpc_dba_fit <- fit_limma_stratum(
  vhpc_dba_expr, vhpc_dba_meta, "vHPC_DBA",
  c("susceptible-control"),
  "auxiliary direction/effect validation; separate strain"
)

message("[", dataset, "] evaluating pre-frozen susceptibility patterns among SD Meta genes")
meta_sd <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))[meta_significant == TRUE]
prefix_table <- function(x, prefix) {
  z <- x[, .(symbol, log2FC, PValue, FDR, significant)]
  setnames(z, names(z)[-1L], paste0(prefix, names(z)[-1L]))
  z
}
stress_matrix <- Reduce(function(a, b) merge(a, b, by = "symbol", all.x = TRUE), list(
  meta_sd,
  prefix_table(mpfc_fit$results[["susceptible-control"]], "mPFC_SC_"),
  prefix_table(mpfc_fit$results[["susceptible-resilient"]], "mPFC_SR_"),
  prefix_table(mpfc_fit$results[["resilient-control"]], "mPFC_RC_"),
  prefix_table(vhpc_c57_fit$results[["susceptible-control"]], "vHPC_C57_SC_"),
  prefix_table(vhpc_c57_fit$results[["susceptible-resilient"]], "vHPC_C57_SR_"),
  prefix_table(vhpc_c57_fit$results[["resilient-control"]], "vHPC_C57_RC_"),
  prefix_table(vhpc_dba_fit$results[["susceptible-control"]], "vHPC_DBA_SC_")
))
stress_matrix[, meta_sign := fifelse(preferred_direction == "Up", 1, -1)]
stress_matrix[, susceptible_directions_concordant :=
                sign(mPFC_SC_log2FC) == meta_sign & sign(mPFC_SR_log2FC) == meta_sign]
stress_matrix[, resilient_closer_to_control := abs(mPFC_RC_log2FC) < abs(mPFC_SC_log2FC)]
stress_matrix[, stress_support_strict := susceptible_directions_concordant & resilient_closer_to_control &
                mPFC_SC_FDR < 0.05 & abs(mPFC_SC_log2FC) >= 0.25 &
                mPFC_SR_FDR < 0.05 & abs(mPFC_SR_log2FC) >= 0.25]
stress_matrix[, stress_support_suggestive := !stress_support_strict & susceptible_directions_concordant &
                resilient_closer_to_control & mPFC_SC_PValue < 0.05 & mPFC_SR_PValue < 0.05]
stress_matrix[, stress_support_direction_only := !stress_support_strict & !stress_support_suggestive &
                susceptible_directions_concordant & resilient_closer_to_control]
stress_matrix[, stress_evidence_class := fifelse(stress_support_strict, "FDR-supported",
                                                  fifelse(stress_support_suggestive, "Nominal trend",
                                                          fifelse(stress_support_direction_only, "Direction only", "Not supported")))]
stress_matrix[, vHPC_C57_direction_support := sign(vHPC_C57_SC_log2FC) == meta_sign]
stress_matrix[, vHPC_DBA_direction_support := sign(vHPC_DBA_SC_log2FC) == meta_sign]
stress_matrix[, stress_evidence_order := match(stress_evidence_class, c("FDR-supported", "Nominal trend", "Direction only", "Not supported"))]
setorder(stress_matrix, stress_evidence_order, meta_FDR)
write_tsv(stress_matrix, "Step5_SD_meta_gene_stress_validation_matrix.tsv")
write_tsv(
  stress_matrix[, .N, by = stress_evidence_class][order(match(stress_evidence_class, c("FDR-supported", "Nominal trend", "Direction only", "Not supported")))],
  "Step5_stress_support_summary.tsv"
)

# Heatmap of all Meta-significant genes in the primary mPFC validation cohort.
hm_genes <- intersect(stress_matrix$symbol, rownames(mpfc_expr))
hm <- mpfc_expr[hm_genes, , drop = FALSE]
hm <- t(scale(t(hm)))
hm[!is.finite(hm)] <- 0
ann <- data.frame(Phenotype = mpfc_fit$metadata$condition, row.names = mpfc_fit$metadata$sample_key)
open_png("Step5_GSE109315_mPFC_Meta_genes_heatmap.png", 8.2, 10)
pheatmap(hm, annotation_col = ann, show_rownames = FALSE, border_color = NA,
         main = "GSE109315 mPFC: SD Meta-significant genes")
dev.off()

message("[", dataset, "] testing SD Meta-up and Meta-down sets by GSEA in all primary contrasts")
sd_sets <- list(
  SD_Meta_Up = meta_sd[preferred_direction == "Up", symbol],
  SD_Meta_Down = meta_sd[preferred_direction == "Down", symbol]
)
stress_gsea <- list()
for (contrast_name in names(mpfc_fit$results)) {
  d <- mpfc_fit$results[[contrast_name]][!is.na(statistic_t)]
  ranks <- d$statistic_t
  names(ranks) <- d$symbol
  ranks <- sort(ranks, decreasing = TRUE)
  set.seed(2026)
  fg <- as.data.table(fgseaMultilevel(sd_sets, ranks, minSize = 10, maxSize = 500, eps = 1e-10, nproc = 1))
  fg[, contrast := contrast_name]
  stress_gsea[[contrast_name]] <- fg
  curves <- lapply(names(sd_sets), function(set_name) {
    row <- fg[pathway == set_name]
    plotEnrichment(sd_sets[[set_name]], ranks) +
      labs(title = set_name,
           subtitle = if (nrow(row)) sprintf("NES=%.2f; BH-FDR=%.3g", row$NES, row$padj) else "Not testable") +
      theme_bw(base_size = 9)
  })
  save_gg(wrap_plots(curves, ncol = 2) + plot_annotation(title = paste0("GSE109315 mPFC: ", contrast_name)),
          paste0("Step5_GSE109315_mPFC_GSEA_", gsub(" ", "_", contrast_name), ".png"), 10, 4.5)
}
stress_gsea_dt <- rbindlist(stress_gsea, fill = TRUE)
stress_gsea_dt[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))]
write_tsv(stress_gsea_dt, "Step5_GSE109315_mPFC_SD_Meta_gene_set_GSEA.tsv")

saveRDS(
  list(mpfc = mpfc_fit, vhpc_c57 = vhpc_c57_fit, vhpc_dba = vhpc_dba_fit,
       stress_validation_matrix = stress_matrix, stress_gsea = stress_gsea_dt),
  proc_path("Step5_GSE109315_stress_validation.rds"), compress = "xz"
)
write_session_snapshot("Step5_GSE109315_sessionInfo.txt")
message("GSE109315 validation complete: strict=", sum(stress_matrix$stress_support_strict),
        "; nominal trend=", sum(stress_matrix$stress_support_suggestive),
        "; direction-only=", sum(stress_matrix$stress_support_direction_only))
