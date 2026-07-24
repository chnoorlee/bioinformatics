#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(RobustRankAggreg)
  library(fgsea)
  library(msigdbr)
  library(patchwork)
})

datasets <- c("GSE166831", "GSE33302", "GSE211088")

load_de <- function(dataset) {
  x <- fread(tab_path(paste0(dataset, "_DEG_all.tsv")))
  if ("statistic" %in% names(x)) x[, rank_stat := statistic]
  if ("statistic_t" %in% names(x)) x[, rank_stat := statistic_t]
  if ("statistic_F" %in% names(x)) x[, rank_stat := sign(log2FC) * sqrt(pmax(statistic_F, 0))]
  x <- x[!is.na(symbol) & !is.na(rank_stat) & is.finite(rank_stat)]
  x <- x[order(symbol, -abs(rank_stat)), .SD[1], by = symbol]
  x[, dataset := dataset]
  x[]
}

de_list <- setNames(lapply(datasets, load_de), datasets)

rra_one <- function(data_names, decreasing = TRUE) {
  glist <- lapply(data_names, function(d) {
    x <- de_list[[d]]
    x[order(rank_stat, decreasing = decreasing), symbol]
  })
  names(glist) <- data_names
  out <- as.data.table(RobustRankAggreg::aggregateRanks(glist = glist, method = "RRA"))
  setnames(out, c("Name", "Score"), c("symbol", "PValue"))
  out[, FDR := p.adjust(PValue, method = "BH")]
  out[]
}

message("Running direction-aware Robust Rank Aggregation on all expression-filtered genes")
rra_up <- rra_one(datasets, TRUE)
rra_down <- rra_one(datasets, FALSE)
setnames(rra_up, c("PValue", "FDR"), c("RRA_up_PValue", "RRA_up_FDR"))
setnames(rra_down, c("PValue", "FDR"), c("RRA_down_PValue", "RRA_down_FDR"))

effect_tables <- lapply(datasets, function(d) {
  x <- de_list[[d]][, .(symbol, log2FC, PValue, FDR, rank_stat)]
  setnames(x, names(x)[-1L], paste0(names(x)[-1L], "_", d))
  x
})
effects <- Reduce(function(a, b) merge(a, b, by = "symbol", all = TRUE), effect_tables)
meta <- Reduce(function(a, b) merge(a, b, by = "symbol", all = TRUE), list(effects, rra_up, rra_down))

lfc_cols <- paste0("log2FC_", datasets)
meta[, n_datasets_tested := rowSums(!is.na(.SD)), .SDcols = lfc_cols]
meta[, n_positive := rowSums(.SD > 0, na.rm = TRUE), .SDcols = lfc_cols]
meta[, n_negative := rowSums(.SD < 0, na.rm = TRUE), .SDcols = lfc_cols]
meta[, preferred_direction := fifelse(
  RRA_up_FDR < RRA_down_FDR, "Up",
  fifelse(RRA_down_FDR < RRA_up_FDR, "Down",
          fifelse(n_positive >= n_negative, "Up", "Down"))
)]
meta[, meta_PValue := fifelse(preferred_direction == "Up", RRA_up_PValue, RRA_down_PValue)]
meta[, meta_FDR := fifelse(preferred_direction == "Up", RRA_up_FDR, RRA_down_FDR)]
meta[, same_direction_n := fifelse(preferred_direction == "Up", n_positive, n_negative)]
meta[, meta_significant := !is.na(meta_FDR) & meta_FDR < 0.05 & same_direction_n >= 2L]

h1 <- "log2FC_GSE166831"
h2 <- "log2FC_GSE33302"
pfc <- "log2FC_GSE211088"
meta[, hippocampal_direction := fifelse(
  !is.na(get(h1)) & !is.na(get(h2)) & get(h1) > 0 & get(h2) > 0, "Up",
  fifelse(!is.na(get(h1)) & !is.na(get(h2)) & get(h1) < 0 & get(h2) < 0, "Down", "Not concordant")
)]
meta[, hippocampal_core := meta_significant & hippocampal_direction == preferred_direction]
meta[, pfc_direction := fifelse(is.na(get(pfc)), "Not tested", fifelse(get(pfc) > 0, "Up", fifelse(get(pfc) < 0, "Down", "Zero")))]
meta[, cross_region_signal := hippocampal_core & pfc_direction == preferred_direction]
meta[, region_direction_conflict := hippocampal_core & pfc_direction %in% c("Up", "Down") & pfc_direction != preferred_direction]
meta[, meta_rank_score := fifelse(
  preferred_direction == "Up", 1, -1
) * (-log10(pmax(meta_PValue, .Machine$double.xmin)) + same_direction_n / 100)]
meta[, meta_rank_magnitude := abs(meta_rank_score)]
setorder(meta, meta_FDR, -same_direction_n, -meta_rank_magnitude)
write_tsv(meta, "Step4_direction_aware_RRA_meta_all_genes.tsv")
write_tsv(meta[meta_significant == TRUE], "Step4_meta_significant_genes.tsv")
write_tsv(meta[hippocampal_core == TRUE], "Step4_SD_hippocampal_core_genes.tsv")
write_tsv(meta[cross_region_signal == TRUE], "Step4_SD_cross_region_genes.tsv")
write_tsv(meta[region_direction_conflict == TRUE], "Step4_region_direction_conflicts.tsv")

meta_summary <- data.table(
  metric = c(
    "genes_in_meta_union", "genes_tested_in_at_least_2_datasets", "meta_significant",
    "meta_significant_up", "meta_significant_down", "hippocampal_core",
    "cross_region_signal", "region_direction_conflict"
  ),
  n = c(
    nrow(meta), sum(meta$n_datasets_tested >= 2), sum(meta$meta_significant),
    sum(meta$meta_significant & meta$preferred_direction == "Up"),
    sum(meta$meta_significant & meta$preferred_direction == "Down"),
    sum(meta$hippocampal_core), sum(meta$cross_region_signal), sum(meta$region_direction_conflict)
  )
)
write_tsv(meta_summary, "Step4_meta_summary.tsv")

message("Running leave-one-dataset-out RRA robustness analyses")
loo_all <- list()
for (omitted in datasets) {
  kept <- setdiff(datasets, omitted)
  up <- rra_one(kept, TRUE)
  down <- rra_one(kept, FALSE)
  setnames(up, c("PValue", "FDR"), c("up_PValue", "up_FDR"))
  setnames(down, c("PValue", "FDR"), c("down_PValue", "down_FDR"))
  z <- merge(up, down, by = "symbol", all = TRUE)
  # Build pair-specific direction counts without relying on suffixed merge names.
  pair_lfc <- merge(
    de_list[[kept[1]]][, .(symbol, lfc1 = log2FC)],
    de_list[[kept[2]]][, .(symbol, lfc2 = log2FC)], by = "symbol", all = TRUE
  )
  z <- merge(z, pair_lfc, by = "symbol", all = TRUE)
  z[, direction := fifelse(up_FDR <= down_FDR, "Up", "Down")]
  z[, same_direction_n := fifelse(direction == "Up", (lfc1 > 0) + (lfc2 > 0), (lfc1 < 0) + (lfc2 < 0))]
  z[, loo_FDR := fifelse(direction == "Up", up_FDR, down_FDR)]
  z[, loo_significant := !is.na(loo_FDR) & loo_FDR < 0.05 & same_direction_n == 2L]
  z[, omitted_dataset := omitted]
  loo_all[[omitted]] <- z
}
loo_long <- rbindlist(loo_all, fill = TRUE)
write_tsv(loo_long, "Step4_leave_one_dataset_out_meta.tsv")
loo_summary <- dcast(loo_long[, .(symbol, omitted_dataset, loo_significant)], symbol ~ omitted_dataset,
                     value.var = "loo_significant", fill = FALSE)
loo_summary[, loo_significant_count := rowSums(.SD), .SDcols = datasets]
write_tsv(loo_summary, "Step4_leave_one_dataset_out_summary.tsv")

threshold_grid <- CJ(FDR_threshold = c(0.01, 0.05, 0.10), abs_log2FC_threshold = c(0.20, 0.25, 0.50))
threshold_sensitivity <- rbindlist(lapply(datasets, function(d) {
  x <- de_list[[d]]
  threshold_grid[, .(
    dataset = d,
    FDR_threshold,
    abs_log2FC_threshold,
    up = sum(x$FDR < FDR_threshold & x$log2FC >= abs_log2FC_threshold, na.rm = TRUE),
    down = sum(x$FDR < FDR_threshold & x$log2FC <= -abs_log2FC_threshold, na.rm = TRUE)
  ), by = .(FDR_threshold, abs_log2FC_threshold)]
}))
threshold_sensitivity[, total := up + down]
write_tsv(threshold_sensitivity, "Step4_bulk_threshold_sensitivity.tsv")

message("Loading versioned MSigDB gene sets for unbiased GSEA")
geneset_cache <- proc_path("MSigDB_2026_1_mouse_four_collections.rds")
if (file.exists(geneset_cache)) {
  msig <- readRDS(geneset_cache)
} else {
  hall <- as.data.table(msigdbr(db_species = "MM", species = "Mus musculus", collection = "MH"))
  hall[, Database := "Hallmark"]
  react <- as.data.table(msigdbr(db_species = "MM", species = "Mus musculus", collection = "M2", subcollection = "CP:REACTOME"))
  react[, Database := "Reactome"]
  gobp <- as.data.table(msigdbr(db_species = "MM", species = "Mus musculus", collection = "M5", subcollection = "GO:BP"))
  gobp[, Database := "GO_BP"]
  kegg <- as.data.table(msigdbr(db_species = "HS", species = "Mus musculus", collection = "C2", subcollection = "CP:KEGG_LEGACY"))
  kegg[, Database := "KEGG"]
  msig <- rbindlist(list(hall, react, gobp, kegg), fill = TRUE, use.names = TRUE)
  msig <- unique(msig[!is.na(gene_symbol) & nzchar(gene_symbol), .(
    Database, pathway = gs_name, gene_symbol, db_version, gs_description,
    gs_source_species, ortholog_sources, num_ortholog_sources
  )])
  saveRDS(msig, geneset_cache, compress = "xz")
}
write_tsv(
  msig[, .(
    db_version = paste(sort(unique(db_version)), collapse = ";"),
    gene_set_count = uniqueN(pathway), gene_count = uniqueN(gene_symbol),
    source_species = paste(sort(unique(gs_source_species)), collapse = ";"),
    orthology_note = ifelse(Database == "KEGG", "Human KEGG Legacy mapped to mouse orthologues by msigdbr", "Mouse-native MSigDB collection")
  ), by = Database],
  "Step4_gene_set_database_versions.tsv"
)

pathways_by_db <- lapply(split(msig, by = "Database", keep.by = FALSE), function(z) split(z$gene_symbol, z$pathway))

rank_profiles <- lapply(datasets, function(d) {
  z <- de_list[[d]][!is.na(rank_stat) & is.finite(rank_stat), .(symbol, rank_stat)]
  ranks <- z$rank_stat
  names(ranks) <- z$symbol
  sort(ranks, decreasing = TRUE)
})
names(rank_profiles) <- datasets
meta_ranks <- meta[n_datasets_tested >= 2 & is.finite(meta_rank_score), .(symbol, meta_rank_score)]
meta_rank_vec <- meta_ranks$meta_rank_score
names(meta_rank_vec) <- meta_ranks$symbol
rank_profiles[["RRA_Meta"]] <- sort(meta_rank_vec, decreasing = TRUE)

gsea_all <- list()
gsea_plot_objects <- list()
for (profile_name in names(rank_profiles)) {
  ranks <- rank_profiles[[profile_name]]
  profile_results <- list()
  for (db in names(pathways_by_db)) {
    message("GSEA: ", profile_name, " / ", db)
    set.seed(2026)
    fg <- suppressWarnings(fgseaMultilevel(
      pathways = pathways_by_db[[db]], stats = ranks,
      minSize = 10, maxSize = 500, eps = 1e-10,
      scoreType = "std", nproc = 1
    ))
    fg <- as.data.table(fg)
    fg[, `:=`(analysis = profile_name, Database = db)]
    profile_results[[db]] <- fg
  }
  prof <- rbindlist(profile_results, fill = TRUE)
  gsea_all[[profile_name]] <- prof
  plot_dt <- prof[order(padj, -abs(NES)), head(.SD, 5L), by = Database]
  plot_dt[, pathway_label := gsub("^(HALLMARK_|REACTOME_|GOBP_|KEGG_)", "", pathway)]
  plot_dt[, pathway_label := gsub("_", " ", pathway_label)]
  plot_dt[, pathway_label := factor(pathway_label, levels = rev(unique(pathway_label)))]
  p <- ggplot(plot_dt, aes(NES, pathway_label, size = -log10(pmax(padj, 1e-300)), color = NES)) +
    geom_point() + facet_wrap(~Database, scales = "free_y", ncol = 2) +
    scale_color_gradient2(low = "#2B6CB0", mid = "white", high = "#C53030", midpoint = 0) +
    labs(title = paste0(profile_name, ": unbiased GSEA (top terms)"), x = "Normalized enrichment score", y = NULL,
         size = expression(-log[10]("BH-FDR")), color = "NES") +
    theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 6.5))
  save_gg(p, paste0("Step4_GSEA_", profile_name, "_top_pathways.png"), 10.5, 8.2)

  top_term <- prof[!is.na(padj)][order(padj, -abs(NES))][1]
  if (nrow(top_term) == 1L) {
    ep <- plotEnrichment(pathways_by_db[[top_term$Database]][[top_term$pathway]], ranks) +
      labs(title = paste0(profile_name, ": ", gsub("_", " ", top_term$pathway)),
           subtitle = sprintf("%s; NES = %.2f; BH-FDR = %.3g", top_term$Database, top_term$NES, top_term$padj)) +
      theme_bw(base_size = 10)
    save_gg(ep, paste0("Step4_GSEA_", profile_name, "_top_enrichment_curve.png"), 8.2, 5.3)
  }
}
gsea_out <- rbindlist(gsea_all, fill = TRUE)
gsea_out[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))]
gsea_out[, abs_NES := abs(NES)]
setorder(gsea_out, analysis, padj, -abs_NES)
write_tsv(gsea_out, "Step4_GSEA_all_results.tsv")

message("Running over-representation analysis after unbiased GSEA")
universe <- meta[n_datasets_tested >= 2, symbol]
queries <- list(
  Meta_significant = meta[meta_significant == TRUE, symbol],
  Hippocampal_core = meta[hippocampal_core == TRUE, symbol],
  Cross_region = meta[cross_region_signal == TRUE, symbol]
)
ora_one <- function(query, universe, db_dt, set_name, database) {
  query <- intersect(unique(query), universe)
  terms <- split(db_dt$gene_symbol, db_dt$pathway)
  n <- length(query)
  N <- length(universe)
  out <- rbindlist(lapply(names(terms), function(term) {
    genes <- intersect(unique(terms[[term]]), universe)
    k <- sum(query %in% genes)
    M <- length(genes)
    p <- if (k > 0L && n > 0L && M > 0L) phyper(k - 1L, M, N - M, n, lower.tail = FALSE) else 1
    data.table(pathway = term, overlap = k, pathway_in_universe = M, query_size = n,
               universe_size = N, PValue = p, overlap_genes = paste(sort(intersect(query, genes)), collapse = ";"))
  }))
  out[, FDR := p.adjust(PValue, method = "BH")]
  out[, `:=`(gene_set = set_name, Database = database, gene_ratio = overlap / pmax(query_size, 1L))]
  out[]
}
msig_by_db <- split(msig, by = "Database", keep.by = FALSE)
ora_all <- rbindlist(lapply(names(queries), function(qn) {
  rbindlist(lapply(names(msig_by_db), function(db) {
    ora_one(queries[[qn]], universe, msig_by_db[[db]], qn, db)
  }))
}), fill = TRUE)
setorder(ora_all, gene_set, FDR, -overlap)
write_tsv(ora_all, "Step4_ORA_all_results.tsv")
ora_plot <- ora_all[overlap >= 2L][order(FDR, -overlap), head(.SD, 5L), by = .(gene_set, Database)]
if (nrow(ora_plot)) {
  ora_plot[, pathway_label := gsub("_", " ", pathway)]
  ora_plot[, pathway_label := factor(pathway_label, levels = rev(unique(pathway_label)))]
  p_ora <- ggplot(ora_plot, aes(gene_ratio, pathway_label, size = overlap, color = -log10(pmax(FDR, 1e-300)))) +
    geom_point() + facet_grid(gene_set ~ Database, scales = "free_y", space = "free_y") +
    scale_color_gradient(low = "#93C5FD", high = "#991B1B") +
    labs(title = "Post-GSEA over-representation analysis", x = "Gene ratio", y = NULL,
         size = "Overlap", color = expression(-log[10]("BH-FDR"))) +
    theme_bw(base_size = 8) + theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 5.7))
  save_gg(p_ora, "Step4_ORA_top_pathways.png", 12, 10)
}

saveRDS(
  list(meta = meta, loo = loo_long, gsea = gsea_out, ora = ora_all,
       rank_profiles = rank_profiles, genesets = msig),
  proc_path("Step4_meta_gsea_ora.rds"), compress = "xz"
)
write_session_snapshot("Step4_meta_gsea_ora_sessionInfo.txt")
message("Meta/GSEA/ORA complete. Meta-significant: ", sum(meta$meta_significant),
        "; hippocampal core: ", sum(meta$hippocampal_core),
        "; cross-region: ", sum(meta$cross_region_signal))
