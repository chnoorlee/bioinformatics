#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
set.seed(2026)

root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
force <- identical(Sys.getenv("FORCE_REANALYSIS", unset = "0"), "1")
rscript <- file.path(R.home("bin"), "Rscript")

stages <- list(
  list("01_audit_inputs.R", "results/tables/Step0_data_QC_summary.tsv"),
  list("02_freeze_design.R", "config/analysis_contract_frozen.tsv.sha256"),
  list("03a_gse166831_bulk.R", "results/tables/GSE166831_DEG_all.tsv"),
  list("03b_gse33302_bulk.R", "results/tables/GSE33302_DEG_all.tsv"),
  list("03c_gse211088_bulk.R", "results/tables/GSE211088_DEG_all.tsv"),
  list("04_meta_gsea_ora.R", "results/tables/Step4_direction_aware_RRA_meta_all_genes.tsv"),
  list("04b_bulk_outlier_sensitivity.R", "results/tables/Step4_outlier_influence_Meta_summary.tsv"),
  list("05_gse109315_stress_validation.R", "results/tables/Step5_SD_meta_gene_stress_validation_matrix.tsv"),
  list("06a_convert_gse211088_snrna_to_sparse.R", "results/tables/GSE211088_snRNA_sparse_conversion_QC.tsv"),
  list("06b_gse211088_snrna_qc_cluster_annotation.R", "data/processed/GSE211088_snRNA_annotated_seurat.rds"),
  list("06c_gse211088_snrna_pseudobulk.R", "results/tables/Step6_SD_meta_gene_snRNA_evidence.tsv"),
  list("07a_gse275205_scrna_qc_annotation.R", "data/processed/GSE275205_scRNA_annotated_seurat.rds"),
  list("07b_gse275205_scrna_pseudobulk.R", "results/tables/Step7_SD_meta_gene_GSE275205_evidence.tsv"),
  list("08_candidate_evidence_matrix.R", "results/tables/Step8_complete_candidate_evidence_matrix.tsv"),
  list("08b_candidate_feasibility_and_final_selection.R", "results/tables/Step8_final_candidate_grading_and_feasibility.tsv"),
  list("09_posthoc_mechanism_network_regulation.R", "results/tables/Step9_posthoc_pyroptosis_evidence_summary.tsv"),
  list("10a_candidate_figures_and_wetlab_plan.R", "results/tables/Step10_minimal_rat_validation_assay_plan.tsv"),
  list("10b_final_candidate_snrna_visualization.R", "results/figures/Fig2F_candidate_snRNA_ViolinPlot_descriptive.png"),
  list("11_finalize_reproducibility.R", "results/tables/final_requirement_audit.tsv")
)

for (stage in stages) {
  script <- file.path(root, "scripts", stage[[1]])
  sentinel <- file.path(root, stage[[2]])
  if (!force && file.exists(sentinel)) {
    message("[skip existing] ", stage[[1]], " -> ", stage[[2]])
    next
  }
  message("[run] ", stage[[1]])
  status <- system2(rscript, script, stdout = "", stderr = "")
  if (!identical(status, 0L)) stop("Stage failed: ", stage[[1]], " (exit status ", status, ")")
  if (!file.exists(sentinel)) stop("Stage completed without expected sentinel: ", stage[[2]])
}

message("All requested stages are complete. FORCE_REANALYSIS=1 reruns every stage from the available raw inputs.")
