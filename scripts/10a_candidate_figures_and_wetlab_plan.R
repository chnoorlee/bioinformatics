#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages(library(patchwork))

final <- fread(tab_path("Step8_final_conditional_A_candidates.tsv"))
candidates <- final$symbol
stopifnot(setequal(candidates, c("Lman2l", "Hdac4", "Crkl")))

message("Generating study workflow and candidate-level summary figures")
workflow <- data.table(
  step = 1:7,
  y = 7:1,
  label = c(
    "Independent SD bulk discovery\nGSE166831 (9 vs 9), GSE33302 (8 vs 9), GSE211088 PFC (5 vs 5)",
    "Direction-aware RRA on all expression-filtered genes\n265 Meta genes; 263 hippocampal core; 261 cross-region",
    "Stress-susceptibility validation (GSE109315)\n0 strict FDR-supported; 18 nominal trends",
    "Animal-level snRNA pseudobulk (GSE211088, 3 vs 3)\n31 Meta genes with same-direction FDR support; no credible microglia cluster",
    "Pooled-library PLX auxiliary analysis (GSE275205)\n2 pools/group; Fos alone met stress + reversal FDR criteria",
    "Evidence matrix + robustness + rat feasibility\n0 strict A; 7 conditional computational A",
    "Minimal pre-validation panel\n3 conditional A: Lman2l, Hdac4, Crkl"
  ),
  color = c("#DBEAFE", "#BFDBFE", "#EDE9FE", "#DCFCE7", "#FEF3C7", "#FCE7F3", "#FECACA")
)
pflow <- ggplot(workflow) +
  geom_segment(data = workflow[step < 7], aes(x = 0, xend = 0, y = y - 0.38, yend = y - 0.62),
               arrow = arrow(length = unit(0.12, "inches")), linewidth = 0.55, color = "grey35") +
  geom_tile(aes(0, y, fill = color), width = 1.75, height = 0.72, color = "grey35", linewidth = 0.5) +
  geom_text(aes(0, y, label = label), size = 3.1, lineheight = 0.95) +
  scale_fill_identity() + coord_cartesian(xlim = c(-1, 1), ylim = c(0.5, 7.5), clip = "off") +
  labs(title = "Study design and evidence flow") +
  theme_void(base_size = 11) + theme(plot.title = element_text(face = "bold", hjust = 0.5))
save_gg(pflow, "Fig1A_study_workflow.png", 9.5, 10)

meta <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))
lfc <- meta[n_datasets_tested == 3, .(symbol, GSE166831 = log2FC_GSE166831,
                                     GSE33302 = log2FC_GSE33302,
                                     GSE211088 = log2FC_GSE211088)]
pairs <- list(c("GSE166831", "GSE33302"), c("GSE166831", "GSE211088"), c("GSE33302", "GSE211088"))
cor_summary <- rbindlist(lapply(pairs, function(pr) {
  data.table(dataset_x = pr[1], dataset_y = pr[2],
             Pearson = cor(lfc[[pr[1]]], lfc[[pr[2]]], use = "complete.obs"),
             Spearman = cor(lfc[[pr[1]]], lfc[[pr[2]]], use = "complete.obs", method = "spearman"),
             n_shared = sum(complete.cases(lfc[, ..pr])))
}))
write_tsv(cor_summary, "Step10_bulk_log2FC_correlation_summary.tsv")
scatter <- lapply(pairs, function(pr) {
  z <- lfc[, .(x = get(pr[1]), y = get(pr[2]))]
  rho <- cor(z$x, z$y, use = "complete.obs", method = "spearman")
  ggplot(z, aes(x, y)) + geom_point(size = 0.45, alpha = 0.18, color = "#1D4ED8") +
    geom_hline(yintercept = 0, linewidth = 0.25, color = "grey60") +
    geom_vline(xintercept = 0, linewidth = 0.25, color = "grey60") +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.65, color = "#B91C1C") +
    labs(title = paste(pr, collapse = " vs "), subtitle = sprintf("Spearman rho = %.3f", rho),
         x = paste0(pr[1], " log2FC"), y = paste0(pr[2], " log2FC")) +
    theme_bw(base_size = 9)
})
save_gg(scatter[[1]] + scatter[[2]] + scatter[[3]] +
          plot_annotation(title = "Cross-dataset effect-size concordance (all genes tested in three datasets)"),
        "Fig1B_bulk_log2FC_correlations.png", 12, 4)

loo <- fread(tab_path("Step4_leave_one_dataset_out_meta.tsv"))
baseline_genes <- meta[meta_significant == TRUE, symbol]
loo_bar <- loo[symbol %in% baseline_genes,
               .(retained = sum(loo_significant), total = .N), by = omitted_dataset]
loo_bar[, fraction := retained / length(baseline_genes)]
pbar <- ggplot(loo_bar, aes(omitted_dataset, retained, fill = omitted_dataset)) +
  geom_col(width = 0.7) + geom_text(aes(label = sprintf("%d / 265", retained)), vjust = -0.3, size = 3) +
  coord_cartesian(ylim = c(0, max(loo_bar$retained) * 1.12)) +
  labs(title = "Leave-one-dataset-out retention", x = "Omitted dataset", y = "Baseline Meta genes retained") +
  theme_bw(base_size = 10) + theme(legend.position = "none", plot.title = element_text(face = "bold"))
candidate_loo <- loo[symbol %in% candidates, .(symbol, omitted_dataset, loo_significant)]
ptile <- ggplot(candidate_loo, aes(omitted_dataset, symbol, fill = loo_significant)) +
  geom_tile(color = "white") +
  scale_fill_manual(values = c(`FALSE` = "#E5E7EB", `TRUE` = "#B91C1C"), labels = c("No", "Yes")) +
  labs(title = "Conditional candidates", x = "Omitted dataset", y = NULL, fill = "Retained") +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1))
save_gg(pbar + ptile + plot_layout(widths = c(1.2, 1)), "Fig1C_leave_one_dataset_out_robustness.png", 10.5, 4.5)

extract_effect <- function(file, comparison, stat_col = NULL, se_col = NULL) {
  x <- fread(tab_path(file))[symbol %in% candidates]
  if (!is.null(se_col)) {
    x[, SE := get(se_col)]
  } else if (!is.null(stat_col)) {
    if (stat_col == "statistic_F") x[, SE := abs(log2FC) / sqrt(pmax(get(stat_col), 1e-12))]
    else x[, SE := abs(log2FC / get(stat_col))]
  } else stop("SE or statistic column is required")
  x[, .(symbol, comparison, log2FC, SE, PValue, FDR)]
}
forest <- rbindlist(list(
  extract_effect("GSE166831_DEG_all.tsv", "SD bulk: GSE166831 hippocampus", se_col = "lfcSE"),
  extract_effect("GSE33302_DEG_all.tsv", "SD bulk: GSE33302 hippocampus", stat_col = "statistic_t"),
  extract_effect("GSE211088_DEG_all.tsv", "SD bulk: GSE211088 PFC", stat_col = "statistic_F"),
  extract_effect("GSE109315_mPFC_C57_susceptible-control_DEG_all.tsv",
                 "Stress: susceptible vs control", stat_col = "statistic_t"),
  extract_effect("GSE109315_mPFC_C57_susceptible-resilient_DEG_all.tsv",
                 "Stress: susceptible vs resilient", stat_col = "statistic_t")
), fill = TRUE)
forest[, `:=`(lower = log2FC - 1.96 * SE, upper = log2FC + 1.96 * SE)]
forest[, comparison := factor(comparison, levels = rev(unique(comparison)))]
write_tsv(forest, "Step10_final_candidate_effect_forest_data.tsv")
pf <- ggplot(forest, aes(log2FC, comparison, color = symbol)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55") +
  geom_errorbarh(aes(xmin = lower, xmax = upper), height = 0.15, position = position_dodge(width = 0.55)) +
  geom_point(position = position_dodge(width = 0.55), size = 2.2) +
  facet_wrap(~symbol, ncol = 1) +
  labs(title = "Effect estimates for conditional candidates",
       subtitle = "Stress-validation effects are nominal trends; error bars show model-based 95% CIs",
       x = "log2 fold change", y = NULL, color = NULL) +
  theme_bw(base_size = 9.5) + theme(plot.title = element_text(face = "bold"), legend.position = "none")
save_gg(pf, "Fig2A_candidate_effect_forest.png", 8.5, 8.2)

load_bulk_expression <- function(dataset) {
  x <- readRDS(proc_path(paste0(dataset, "_bulk_analysis.rds")))
  expr <- if (dataset == "GSE166831") x$vst else if (dataset == "GSE33302") x$expression else x$logCPM
  md <- as.data.table(x$metadata)
  z <- expr[intersect(candidates, rownames(expr)), , drop = FALSE]
  z <- t(scale(t(z)))
  dt <- melt(data.table(symbol = rownames(z), as.data.table(z)), id.vars = "symbol",
             variable.name = "sample_key", value.name = "within_dataset_z")
  dt <- merge(dt, md[, .(sample_key, condition)], by = "sample_key", all.x = TRUE)
  dt[, dataset := dataset]
  dt
}
bulk_expr <- rbindlist(lapply(c("GSE166831", "GSE33302", "GSE211088"), load_bulk_expression))
write_tsv(bulk_expr, "Step10_final_candidate_bulk_expression_zscores.tsv")
pb <- ggplot(bulk_expr, aes(condition, within_dataset_z, fill = condition)) +
  geom_boxplot(width = 0.62, outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.12, size = 1.25, alpha = 0.8) +
  facet_grid(symbol ~ dataset, scales = "free_y") +
  labs(title = "Sample-level expression of conditional candidates",
       subtitle = "Values are z-scored within gene and dataset; each point is one animal",
       x = NULL, y = "Within-dataset expression z-score", fill = "Group") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"), legend.position = "top")
save_gg(pb, "Fig2B_candidate_bulk_expression.png", 10.5, 7.5)

sn_effect <- fread(tab_path("GSE211088_snRNA_pseudobulk_all_celltypes_DEG.tsv"))[
  symbol %in% candidates, .(symbol, cell_type, log2FC, PValue, FDR)
]
sn_effect[, evidence := fifelse(FDR < 0.05, "BH-FDR < 0.05",
                                fifelse(PValue < 0.05, "Nominal P < 0.05", "Not supported"))]
write_tsv(sn_effect, "Step10_final_candidate_snRNA_pseudobulk_effects.tsv")
psn <- ggplot(sn_effect, aes(cell_type, symbol, fill = log2FC)) +
  geom_tile(color = "white") +
  geom_point(aes(shape = evidence), size = 2.1, color = "black") +
  scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#B91C1C", midpoint = 0) +
  scale_shape_manual(values = c("BH-FDR < 0.05" = 8, "Nominal P < 0.05" = 21, "Not supported" = 1)) +
  labs(title = "Animal-level snRNA pseudobulk effects",
       subtitle = "HC n=3 and SD n=3; symbols distinguish FDR, nominal trend and no support",
       x = NULL, y = NULL, fill = "log2FC", shape = "Evidence") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"),
                                  axis.text.x = element_text(angle = 40, hjust = 1))
save_gg(psn, "Fig2C_candidate_snRNA_pseudobulk_effects.png", 9.2, 4.6)

message("Writing minimal rat validation plan with animal-level statistical units")
candidate_plan <- final[, .(
  target = symbol,
  expected_direction_CSD_vs_control = preferred_direction,
  discovery_meta_FDR = meta_FDR,
  stress_validation = stress_evidence_class,
  snRNA_localization = primary_cell_type,
  snRNA_differential_support = fifelse(snRNA_FDR_support, "BH-FDR support",
                                       fifelse(snRNA_nominal_support, "Nominal trend", "None")),
  rat_symbol, antibody_product, antibody_url,
  intervention_option, selective_inhibitor_status,
  evidence_grade = final_grade
)]
write_tsv(candidate_plan, "Step10_minimal_rat_candidate_panel.tsv")

assay_plan <- rbindlist(list(
  data.table(
    phase = "Pre-validation", assay = "RT-qPCR", target = candidates,
    tissue = "Existing CSD rat hippocampus", biological_unit = "One rat",
    minimum_recommendation = "At least 6 animals/group if available; report actual n and attrition",
    technical_replication = "Technical triplicate; average wells before animal-level analysis",
    normalization = "Use >=2 validated stable reference genes; geometric mean; 2^-DeltaDeltaCt",
    statistics = "Two-group animal-level model; BH correction across 3 candidate genes",
    success_rule = paste0("Direction agrees with mouse Meta (", final$preferred_direction, ") and BH-FDR < 0.05"),
    limitation = "Primer sequences must pass rat Primer-BLAST and efficiency 90-110% before use"
  ),
  data.table(
    phase = "Pre-validation", assay = "Western blot", target = candidates,
    tissue = "Same hippocampal cohort where protein remains available", biological_unit = "One rat",
    minimum_recommendation = "At least 6 animals/group; randomize lane order and blind quantification",
    technical_replication = "Do not treat repeated membranes/exposures as biological replicates",
    normalization = "Prefer stain-free/total-protein normalization; pre-test linear exposure range",
    statistics = "Animal-level comparison; BH correction across candidate proteins",
    success_rule = "Single band at expected molecular weight plus direction agreement",
    limitation = "Vendor cross-reactivity is not a substitute for tissue-specific pilot validation"
  ),
  data.table(
    phase = "Localization", assay = "Double immunofluorescence", target = candidates,
    tissue = "Hippocampal sections from the same animals", biological_unit = "One rat (fields nested within animal)",
    minimum_recommendation = ">=3 matched sections/animal; identical acquisition settings",
    technical_replication = "Aggregate fields/sections to one value per animal",
    normalization = "Report positive-cell fraction and/or intensity within marker-positive masks",
    statistics = "Animal-level mixed/aggregated analysis; not field-level pseudoreplication",
    success_rule = "Reproducible co-localization pattern with Iba1, NeuN or GFAP",
    limitation = "Include no-primary and single-stain controls; endothelial/VLMC localization may require a later marker panel"
  )
), fill = TRUE)
assay_plan[assay == "Double immunofluorescence", marker_panel := "Iba1;NeuN;GFAP"]
write_tsv(assay_plan, "Step10_minimal_rat_validation_assay_plan.tsv")

decision_rules <- data.table(
  outcome = c(
    "RNA and protein both reproduce expected direction",
    "RNA reproduces but protein does not",
    "Only one candidate reproduces",
    "Inflammatory/IL-1 signal without CASP1 cleavage or GSDMD-N",
    "CASP1 cleavage, GSDMD-N and lytic-death evidence all present"
  ),
  action = c(
    "Advance to perturbation pilot; choose the most reproducible and technically tractable target",
    "Treat as transcript-level association; investigate translation/isoform/antibody issues before intervention",
    "Advance only the reproduced candidate; do not preserve a multi-gene narrative",
    "Describe as neuroinflammatory signaling, not pyroptosis",
    "A separate adequately controlled study may test a pyroptosis mechanism"
  )
)
write_tsv(decision_rules, "Step10_wetlab_go_no_go_rules.tsv")

write_session_snapshot("Step10_candidate_figures_wetlab_plan_sessionInfo.txt")
message("Candidate summary figures and minimal validation plan complete")
