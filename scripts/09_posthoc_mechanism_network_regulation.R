#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(limma)
  library(msigdbr)
  library(UCell)
  library(Seurat)
  library(igraph)
  library(jsonlite)
  library(patchwork)
})

final <- fread(tab_path("Step8_final_conditional_A_candidates.tsv"))
candidate_genes <- unique(final$symbol)
stopifnot(length(candidate_genes) == 3L)
meta <- fread(tab_path("Step4_direction_aware_RRA_meta_all_genes.tsv"))
gsea <- fread(tab_path("Step4_GSEA_all_results.tsv"))
msig <- readRDS(proc_path("MSigDB_2026_1_mouse_four_collections.rds"))

message("Post hoc audit of pyroptosis, inflammasomes and IL-1 signaling")
mechanism_pattern <- "PYROPT|INFLAMMASOME|INTERLEUKIN_1_SIGNAL"
targeted_gsea <- gsea[grepl(mechanism_pattern, pathway, ignore.case = TRUE)]
targeted_gsea[, significant := !is.na(padj) & padj < 0.05]
setorder(targeted_gsea, pathway, analysis)
write_tsv(targeted_gsea, "Step9_posthoc_pyroptosis_inflammasome_GSEA_audit.tsv")

core <- fread(file.path(project_root, "config", "posthoc_pyroptosis_core_frozen.tsv"))
core_effects <- merge(core, meta, by = "symbol", all.x = TRUE)
core_effects[, stable_meta_support := !is.na(meta_significant) & meta_significant]
write_tsv(core_effects, "Step9_posthoc_pyroptosis_core_gene_effects.tsv")

target_summary <- data.table(
  metric = c(
    "targeted_GSEA_tests", "targeted_GSEA_FDR_significant",
    "targeted_terms_significant_in_at_least_2_bulk_datasets",
    "core_genes_Meta_significant", "P2rx7_Meta_significant"
  ),
  value = c(
    nrow(targeted_gsea), sum(targeted_gsea$significant),
    targeted_gsea[analysis != "RRA_Meta" & significant == TRUE,
                  .N, by = pathway][N >= 2, .N],
    sum(core_effects$stable_meta_support, na.rm = TRUE),
    core_effects[symbol == "P2rx7", sum(stable_meta_support, na.rm = TRUE)]
  ),
  interpretation = c(
    "Post hoc only; not used for candidate screening",
    "BH-FDR < 0.05",
    "Required for repeatable pathway-level support",
    "Direction-aware RRA Meta FDR < 0.05",
    "The pre-existing P2RX7 hypothesis was not privileged"
  )
)
write_tsv(target_summary, "Step9_posthoc_pyroptosis_evidence_summary.tsv")

if (nrow(targeted_gsea)) {
  gd <- targeted_gsea[, .(analysis, pathway, NES, padj)]
  gd[, pathway_label := gsub("^(GOBP_|REACTOME_)", "", pathway)]
  gd[, pathway_label := gsub("_", " ", pathway_label)]
  gd[, analysis := factor(analysis, levels = c("GSE166831", "GSE33302", "GSE211088", "RRA_Meta"))]
  gd[, sig_shape := padj < 0.05]
  p <- ggplot(gd, aes(analysis, pathway_label, fill = NES, alpha = -log10(pmax(padj, 1e-8)))) +
    geom_tile(color = "white") +
    scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#B91C1C", midpoint = 0) +
    scale_alpha(range = c(0.45, 1)) +
    labs(title = "Post hoc pyroptosis and inflammasome pathway audit",
         subtitle = "No term was used to select candidates; fill shows NES and opacity shows BH-FDR",
         x = NULL, y = NULL, fill = "NES", alpha = expression(-log[10]("BH-FDR"))) +
    theme_bw(base_size = 8) +
    theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 6.5),
          axis.text.x = element_text(angle = 25, hjust = 1))
  save_gg(p, "Step9_posthoc_pyroptosis_inflammasome_GSEA_heatmap.png", 9.5, 7.2)
}

message("Scoring post hoc mechanism modules in GSE275205; inference remains pool-level")
module_cache <- proc_path("GSE275205_posthoc_UCell_module_scores.rds")
module_sets <- list(
  Pyroptosis_core = core$symbol,
  Reactome_pyroptosis = msig[pathway == "REACTOME_PYROPTOSIS", unique(gene_symbol)],
  Reactome_inflammasomes = msig[pathway == "REACTOME_INFLAMMASOMES", unique(gene_symbol)],
  Reactome_IL1_signaling = msig[pathway == "REACTOME_INTERLEUKIN_1_SIGNALING", unique(gene_symbol)],
  Hallmark_TNFA_NFKB = msig[pathway == "HALLMARK_TNFA_SIGNALING_VIA_NFKB", unique(gene_symbol)],
  Hallmark_inflammatory_response = msig[pathway == "HALLMARK_INFLAMMATORY_RESPONSE", unique(gene_symbol)]
)
module_sets <- module_sets[vapply(module_sets, length, integer(1)) >= 5L]
write_tsv(rbindlist(lapply(names(module_sets), function(nm) {
  data.table(module = nm, symbol = sort(unique(module_sets[[nm]])))
})), "Step9_posthoc_module_gene_membership.tsv")

if (file.exists(module_cache)) {
  pool_scores <- readRDS(module_cache)
} else {
  seu <- readRDS(proc_path("GSE275205_scRNA_annotated_seurat.rds"))
  seu <- UCell::AddModuleScore_UCell(
    seu, features = module_sets, assay = "RNA", slot = "counts",
    name = "_UCell", ncores = 1
  )
  score_cols <- paste0(names(module_sets), "_UCell")
  md <- as.data.table(seu@meta.data, keep.rownames = "cell_id_full")
  pool_scores <- md[, c(
    list(n_cells = .N),
    lapply(.SD, mean, na.rm = TRUE)
  ), by = .(sample_key, condition, intervention, cohort, experimental_group, cell_type),
  .SDcols = score_cols]
  saveRDS(pool_scores, module_cache, compress = "xz")
  rm(seu)
  gc()
}
write_tsv(pool_scores, "Step9_GSE275205_pool_level_UCell_module_scores.tsv")

module_cols <- paste0(names(module_sets), "_UCell")
run_score_pair <- function(cell, treated_group, reference_group, contrast_name) {
  z <- pool_scores[cell_type == cell & experimental_group %in% c(treated_group, reference_group) & n_cells >= 20]
  if (uniqueN(z$sample_key[z$experimental_group == treated_group]) < 2L ||
      uniqueN(z$sample_key[z$experimental_group == reference_group]) < 2L) return(NULL)
  z[, trt := factor(experimental_group, levels = c(reference_group, treated_group))]
  z[, cohort := factor(cohort)]
  z <- z[order(sample_key)]
  mat <- t(as.matrix(z[, ..module_cols]))
  colnames(mat) <- z$sample_key
  rownames(mat) <- sub("_UCell$", "", rownames(mat))
  design <- model.matrix(~cohort + trt, data = z)
  fit <- eBayes(lmFit(mat, design), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = ncol(design), number = Inf, sort.by = "none")
  out <- as.data.table(tt, keep.rownames = "module")
  setnames(out, c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B"),
           c("score_difference", "mean_score", "statistic_t", "PValue", "FDR", "log_odds"))
  out[, `:=`(cell_type = cell, contrast = contrast_name,
             treated = treated_group, reference = reference_group,
             pools_treated = uniqueN(z$sample_key[z$experimental_group == treated_group]),
             pools_reference = uniqueN(z$sample_key[z$experimental_group == reference_group]),
             inference_limit = "Auxiliary pooled-library inference; n=2 pools/group")]
  out[]
}

eligible_cells <- pool_scores[n_cells >= 20, .(n_pools = uniqueN(sample_key)), by = cell_type][n_pools >= 4, cell_type]
module_tests <- rbindlist(lapply(eligible_cells, function(cell) {
  rbindlist(list(
    run_score_pair(cell, "Stress_Vehicle", "Control_Vehicle", "Vehicle_Stress"),
    run_score_pair(cell, "Stress_PLX", "Stress_Vehicle", "PLX_in_Stress"),
    run_score_pair(cell, "Control_PLX", "Control_Vehicle", "PLX_in_Control")
  ), fill = TRUE)
}), fill = TRUE)
if (nrow(module_tests)) {
  module_tests[, FDR_global := p.adjust(PValue, method = "BH")]
  module_tests[, significant_global := FDR_global < 0.05]
}
write_tsv(module_tests, "Step9_GSE275205_pool_level_module_tests.tsv")

module_plot <- pool_scores[cell_type %in% c("Microglia", "Astrocyte", "Endothelial"),
                           c("sample_key", "experimental_group", "cell_type", module_cols), with = FALSE]
module_plot <- melt(module_plot, id.vars = c("sample_key", "experimental_group", "cell_type"),
                    variable.name = "module", value.name = "UCell_score")
module_plot[, module := sub("_UCell$", "", module)]
pmod <- ggplot(module_plot, aes(experimental_group, UCell_score, color = experimental_group, group = sample_key)) +
  geom_point(size = 1.7) +
  facet_grid(module ~ cell_type, scales = "free_y") +
  labs(title = "GSE275205 post hoc pathway scores at pooled-library level",
       subtitle = "Each point is one pooled library (3 mice/pool); descriptive and auxiliary only",
       x = NULL, y = "Mean UCell score", color = "Group") +
  theme_bw(base_size = 7.5) +
  theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none")
save_gg(pmod, "Step9_GSE275205_pool_level_mechanism_module_scores.png", 11.5, 10)

message("Querying STRING for candidate-only and contextual protein networks")
string_ids <- paste(candidate_genes, collapse = "%0d")
mapping_url <- paste0(
  "https://string-db.org/api/tsv/get_string_ids?identifiers=", string_ids,
  "&species=10090&limit=1"
)
direct_url <- paste0(
  "https://string-db.org/api/tsv/network?identifiers=", string_ids,
  "&species=10090&required_score=400&network_type=functional&add_nodes=0"
)
context_url <- paste0(
  "https://string-db.org/api/tsv/network?identifiers=", string_ids,
  "&species=10090&required_score=400&network_type=functional&add_nodes=10"
)
string_mapping <- tryCatch(fread(mapping_url), error = function(e) data.table())
string_direct <- tryCatch(fread(direct_url), error = function(e) data.table())
string_context <- tryCatch(fread(context_url), error = function(e) data.table())
write_tsv(string_mapping, "Step9_STRING_candidate_mapping.tsv")
write_tsv(string_direct, "Step9_STRING_candidate_direct_edges.tsv")
write_tsv(string_context, "Step9_STRING_candidate_context_edges.tsv")
write_tsv(data.table(
  query = c("mapping", "candidate_only", "candidate_plus_10_context_nodes"),
  url = c(mapping_url, direct_url, context_url),
  purpose = c("Identifier audit", "Test direct connectivity among candidates",
              "Context visualization only; never used to rank candidates")
), "Step9_STRING_query_audit.tsv")

vertices <- data.table(name = unique(c(candidate_genes,
                                        string_context$preferredName_A,
                                        string_context$preferredName_B)))
vertices <- vertices[!is.na(name) & nzchar(name)]
vertices[, candidate := name %in% candidate_genes]
if (nrow(string_context)) {
  edge_df <- string_context[, .(from = preferredName_A, to = preferredName_B, score)]
  graph <- graph_from_data_frame(edge_df, directed = FALSE, vertices = vertices)
} else {
  graph <- make_empty_graph(n = nrow(vertices), directed = FALSE)
  V(graph)$name <- vertices$name
}
set.seed(2026)
lay <- layout_with_fr(graph)
node_candidate <- V(graph)$name %in% candidate_genes
open_png("Step9_STRING_candidate_context_network.png", 8, 6.8)
plot(graph, layout = lay,
     vertex.color = ifelse(node_candidate, "#B91C1C", "#93C5FD"),
     vertex.size = ifelse(node_candidate, 18, 10),
     vertex.label.cex = ifelse(node_candidate, 0.9, 0.65),
     vertex.label.color = "black", vertex.frame.color = "white",
     edge.width = if (ecount(graph)) 0.5 + 2.5 * E(graph)$score else 1,
     edge.color = "grey65",
     main = "STRING functional context of conditional candidates\nContext nodes are not candidate-ranking evidence")
dev.off()

write_tsv(data.table(
  candidate_count = length(candidate_genes),
  direct_candidate_edges = nrow(string_direct),
  contextual_edges = nrow(string_context),
  interpretation = ifelse(nrow(string_direct) == 0L,
                          "No medium-confidence direct STRING edge among the three candidates",
                          "At least one medium-confidence direct candidate edge"),
  prohibition = "PPI degree was not used for selection or importance claims"
), "Step9_STRING_interpretation.tsv")

message("Running post-selection transcription-factor target over-representation analysis")
tft_cache <- proc_path("MSigDB_2026_1_mouse_TFT_GTRD.rds")
if (file.exists(tft_cache)) {
  tft <- readRDS(tft_cache)
} else {
  tft <- as.data.table(msigdbr(db_species = "HS", species = "Mus musculus",
                              collection = "C3", subcollection = "TFT:GTRD"))
  tft <- unique(tft[!is.na(gene_symbol) & nzchar(gene_symbol),
                    .(pathway = gs_name, gene_symbol, db_version, gs_description,
                      ortholog_sources, num_ortholog_sources)])
  saveRDS(tft, tft_cache, compress = "xz")
}
universe <- meta[n_datasets_tested >= 2, unique(symbol)]
tf_sets <- split(tft$gene_symbol, tft$pathway)
tf_queries <- list(
  Meta_up = meta[meta_significant & preferred_direction == "Up", symbol],
  Meta_down = meta[meta_significant & preferred_direction == "Down", symbol]
)
tf_ora <- rbindlist(lapply(names(tf_queries), function(qn) {
  query <- intersect(tf_queries[[qn]], universe)
  out <- rbindlist(lapply(names(tf_sets), function(term) {
    genes <- intersect(unique(tf_sets[[term]]), universe)
    k <- sum(query %in% genes)
    data.table(
      direction = qn, TF_target_set = term, overlap = k,
      query_size = length(query), target_set_size = length(genes), universe_size = length(universe),
      PValue = if (k) phyper(k - 1, length(genes), length(universe) - length(genes),
                            length(query), lower.tail = FALSE) else 1,
      overlap_genes = paste(sort(intersect(query, genes)), collapse = ";")
    )
  }))
  out[, FDR := p.adjust(PValue, method = "BH")]
  out
}), fill = TRUE)
setorder(tf_ora, direction, FDR, -overlap)
write_tsv(tf_ora, "Step9_TF_target_ORA_MSigDB_GTRD.tsv")
write_tsv(tf_ora[FDR < 0.05 & overlap >= 3], "Step9_TF_target_ORA_significant.tsv")

candidate_tf <- unique(tft[gene_symbol %in% candidate_genes,
                           .(candidate = gene_symbol, TF_target_set = pathway, db_version)])
write_tsv(candidate_tf, "Step9_candidate_TF_target_membership.tsv")

message("Calculating sample-level candidate-pathway correlations in each bulk dataset")
top_pathways <- gsea[analysis == "RRA_Meta" & !is.na(padj) & padj < 0.05][order(padj, -abs(NES))]
top_pathways <- top_pathways[!duplicated(Database)][seq_len(min(.N, 6L))]
if (nrow(top_pathways) < 6L) {
  extra <- gsea[analysis == "RRA_Meta" & !is.na(padj)][order(padj, -abs(NES))]
  top_pathways <- unique(rbind(top_pathways, extra), by = "pathway")[seq_len(min(.N, 6L))]
}
score_sets <- setNames(lapply(top_pathways$pathway, function(p) msig[pathway == p, unique(gene_symbol)]),
                       top_pathways$pathway)
write_tsv(top_pathways[, .(Database, pathway, NES, padj)], "Step9_candidate_correlation_pathway_selection.tsv")

load_expression <- function(dataset) {
  x <- readRDS(proc_path(paste0(dataset, "_bulk_analysis.rds")))
  if (dataset == "GSE166831") return(x$vst)
  if (dataset == "GSE33302") return(x$expression)
  x$logCPM
}

correlations <- rbindlist(lapply(c("GSE166831", "GSE33302", "GSE211088"), function(dataset) {
  expr <- load_expression(dataset)
  rbindlist(lapply(candidate_genes, function(gene) {
    if (!gene %in% rownames(expr)) return(NULL)
    rbindlist(lapply(names(score_sets), function(pathway) {
      members <- setdiff(intersect(score_sets[[pathway]], rownames(expr)), gene)
      if (length(members) < 5L) return(NULL)
      z <- t(scale(t(expr[members, , drop = FALSE])))
      z[!is.finite(z)] <- 0
      pathway_score <- colMeans(z)
      ct <- suppressWarnings(cor.test(as.numeric(expr[gene, ]), pathway_score,
                                      method = "spearman", exact = FALSE))
      data.table(dataset, candidate = gene, pathway,
                 n_samples = ncol(expr), n_pathway_genes = length(members),
                 Spearman_rho = unname(ct$estimate), PValue = ct$p.value,
                 candidate_removed_from_score = TRUE)
    }), fill = TRUE)
  }), fill = TRUE)
}), fill = TRUE)
correlations[, FDR := p.adjust(PValue, method = "BH"), by = dataset]
write_tsv(correlations, "Step9_candidate_pathway_sample_level_correlations.tsv")

if (nrow(correlations)) {
  cd <- copy(correlations)
  cd[, pathway_label := gsub("^(HALLMARK_|REACTOME_|GOBP_|KEGG_)", "", pathway)]
  cd[, pathway_label := gsub("_", " ", pathway_label)]
  cd[, candidate := factor(candidate, levels = candidate_genes)]
  pc <- ggplot(cd, aes(candidate, pathway_label, fill = Spearman_rho)) +
    geom_tile(color = "white") + facet_wrap(~dataset, nrow = 1) +
    scale_fill_gradient2(low = "#2B6CB0", mid = "white", high = "#B91C1C", midpoint = 0,
                         limits = c(-1, 1)) +
    labs(title = "Candidate-pathway correlations across independent bulk datasets",
         subtitle = "Spearman correlation across biological samples; candidate removed from each pathway score",
         x = NULL, y = NULL, fill = "rho") +
    theme_bw(base_size = 8) + theme(plot.title = element_text(face = "bold"),
                                    axis.text.x = element_text(angle = 45, hjust = 1))
  save_gg(pc, "Step9_candidate_pathway_correlation_heatmap.png", 11.5, 5.8)
}

write_session_snapshot("Step9_posthoc_mechanism_network_regulation_sessionInfo.txt")
message("Post hoc mechanism analyses complete")
