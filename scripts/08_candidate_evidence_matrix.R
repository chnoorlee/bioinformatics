#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(patchwork)
})

meta <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))
stress <- fread(tab_path("Step5_SD_meta_gene_stress_validation_matrix.tsv"))
snrna <- fread(tab_path("Step6_SD_meta_gene_snRNA_evidence.tsv"))
plx <- fread(tab_path("Step7_SD_meta_gene_GSE275205_evidence.tsv"))
outlier <- fread(tab_path("Step4_outlier_influence_Meta_gene_details.tsv"))
loo <- fread(tab_path("Step4_leave_one_dataset_out_summary.tsv"))

stress_keep <- stress[, .(
  symbol, mPFC_SC_log2FC, mPFC_SC_PValue, mPFC_SC_FDR,
  mPFC_SR_log2FC, mPFC_SR_PValue, mPFC_SR_FDR,
  mPFC_RC_log2FC, mPFC_RC_PValue, mPFC_RC_FDR,
  susceptible_directions_concordant, resilient_closer_to_control,
  stress_support_strict, stress_support_suggestive, stress_support_direction_only,
  stress_evidence_class, vHPC_C57_direction_support, vHPC_DBA_direction_support
)]
snrna_keep <- snrna[, .(
  symbol, primary_cell_type, primary_mean_logCPM, primary_expressing_samples,
  snRNA_FDR_support, snRNA_nominal_support,
  supporting_celltypes_FDR, supporting_celltypes_nominal
)]
plx_keep <- plx[, .(
  symbol, GSE275205_stress_FDR_support, GSE275205_stress_nominal_support,
  stress_supporting_celltypes_FDR, stress_supporting_celltypes_nominal,
  PLX_reversal_FDR_support, PLX_reversal_nominal_support,
  PLX_reversal_celltypes_FDR, PLX_reversal_celltypes_nominal
)]
outlier_keep <- outlier[, .(
  symbol, sensitivity_direction, sensitivity_FDR,
  robust_to_flagged_sample_exclusion
)]
loo_keep <- loo[, .(symbol, loo_significant_count)]

evidence <- Reduce(
  function(a, b) merge(a, b, by = "symbol", all.x = TRUE),
  list(meta, stress_keep, snrna_keep, plx_keep, outlier_keep, loo_keep)
)

logical_cols <- c(
  "stress_support_strict", "stress_support_suggestive", "stress_support_direction_only",
  "snRNA_FDR_support", "snRNA_nominal_support",
  "GSE275205_stress_FDR_support", "GSE275205_stress_nominal_support",
  "PLX_reversal_FDR_support", "PLX_reversal_nominal_support",
  "robust_to_flagged_sample_exclusion"
)
for (cc in logical_cols) evidence[is.na(get(cc)), (cc) := FALSE]
evidence[is.na(loo_significant_count), loo_significant_count := 0L]

# The strict and conditional tiers are deliberately separated. A nominal stress
# trend is never promoted to FDR significance; it can only support a conditional
# priority tier for wet-lab pre-validation.
evidence[, any_snrna_support := snRNA_FDR_support | snRNA_nominal_support]
evidence[, any_gse275205_stress_support := GSE275205_stress_FDR_support | GSE275205_stress_nominal_support]
evidence[, any_plx_reversal := PLX_reversal_FDR_support | PLX_reversal_nominal_support]
evidence[, strict_computational_A :=
           meta_significant & hippocampal_core & cross_region_signal &
           stress_support_strict & any_snrna_support &
           robust_to_flagged_sample_exclusion]
evidence[, conditional_computational_A :=
           meta_significant & hippocampal_core & cross_region_signal &
           stress_support_suggestive & any_snrna_support &
           robust_to_flagged_sample_exclusion]
evidence[, computational_B :=
           meta_significant & hippocampal_core &
           (stress_support_suggestive | stress_support_direction_only) &
           !conditional_computational_A]

evidence[, evidence_score :=
           4 * strict_computational_A +
           2 * conditional_computational_A +
           2 * snRNA_FDR_support + snRNA_nominal_support +
           2 * GSE275205_stress_FDR_support + GSE275205_stress_nominal_support +
           2 * PLX_reversal_FDR_support + PLX_reversal_nominal_support +
           robust_to_flagged_sample_exclusion + pmin(loo_significant_count, 3L)]
evidence[, evidence_tier_without_feasibility := fcase(
  strict_computational_A, "Strict computational A",
  conditional_computational_A, "Conditional computational A (stress evidence is nominal trend)",
  computational_B, "Computational B",
  meta_significant, "Meta-only / incomplete downstream support",
  default = "Not Meta-significant"
)]

setorder(evidence, -strict_computational_A, -conditional_computational_A,
         -evidence_score, meta_FDR)
write_tsv(evidence, "Step8_complete_candidate_evidence_matrix.tsv")
write_tsv(evidence[meta_significant == TRUE], "Step8_Meta_gene_evidence_matrix.tsv")
write_tsv(evidence[conditional_computational_A == TRUE],
          "Step8_conditional_A_feasibility_shortlist.tsv")
write_tsv(evidence[computational_B == TRUE], "Step8_computational_B_candidates.tsv")

tier_summary <- evidence[, .N, by = evidence_tier_without_feasibility][order(-N)]
write_tsv(tier_summary, "Step8_candidate_tier_summary_before_feasibility.tsv")

priority <- evidence[conditional_computational_A == TRUE]
heat_cols <- c(
  "meta_significant", "hippocampal_core", "cross_region_signal",
  "robust_to_flagged_sample_exclusion", "stress_support_suggestive",
  "snRNA_FDR_support", "snRNA_nominal_support",
  "GSE275205_stress_FDR_support", "GSE275205_stress_nominal_support",
  "PLX_reversal_FDR_support", "PLX_reversal_nominal_support"
)
if (nrow(priority)) {
  hm <- melt(priority[, c("symbol", heat_cols), with = FALSE], id.vars = "symbol",
             variable.name = "evidence", value.name = "supported")
  hm[, evidence := factor(evidence, levels = heat_cols,
                          labels = c("Meta FDR", "Hippocampal concordance", "PFC same direction",
                                     "Outlier-robust", "GSE109315 nominal trend",
                                     "snRNA FDR", "snRNA nominal", "GSE275205 FDR",
                                     "GSE275205 nominal", "PLX reversal FDR", "PLX reversal nominal"))]
  priority_order <- priority[order(-evidence_score, meta_FDR), symbol]
  hm[, symbol := factor(symbol, levels = rev(priority_order))]
  p <- ggplot(hm, aes(evidence, symbol, fill = supported)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_manual(values = c(`FALSE` = "#E5E7EB", `TRUE` = "#B91C1C"),
                      labels = c("No", "Yes")) +
    labs(title = "Evidence matrix for conditional computational candidates",
         subtitle = "GSE109315 support is a nominal trend, not BH-FDR significance",
         x = NULL, y = NULL, fill = "Support") +
    theme_bw(base_size = 9) +
    theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 45, hjust = 1))
  save_gg(p, "Step8_conditional_candidate_evidence_heatmap.png", 11.5, 5.8)
}

# Audit the previously hypothesized P2rx7 without allowing it to influence selection.
p2rx7 <- evidence[symbol == "P2rx7"]
if (!nrow(p2rx7)) {
  p2rx7 <- data.table(symbol = "P2rx7", selection_status = "Not present after expression filtering")
} else {
  p2rx7[, selection_status := fifelse(
    meta_significant, "Meta-significant", "Not Meta-significant; excluded from candidate shortlist"
  )]
}
write_tsv(p2rx7, "Step8_P2rx7_unbiased_selection_audit.tsv")

write_session_snapshot("Step8_candidate_evidence_matrix_sessionInfo.txt")
message("Evidence matrix complete. Strict computational A: ", sum(evidence$strict_computational_A),
        "; conditional computational A: ", sum(evidence$conditional_computational_A),
        "; computational B: ", sum(evidence$computational_B))
