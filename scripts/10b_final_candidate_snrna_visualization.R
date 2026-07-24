#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(patchwork)
})

candidates <- fread(tab_path("Step8_final_conditional_A_candidates.tsv"))$symbol
stopifnot(length(candidates) == 3L)
cache <- proc_path("GSE211088_snRNA_candidate_balanced_subset.rds")

if (file.exists(cache)) {
  small <- readRDS(cache)
} else {
  message("Loading full GSE211088 snRNA object once to create a balanced visualization subset")
  seu <- readRDS(proc_path("GSE211088_snRNA_annotated_seurat.rds"))
  stopifnot(all(candidates %in% rownames(seu)))
  md <- as.data.table(seu@meta.data, keep.rownames = "cell_id")
  set.seed(2026)
  keep <- md[, .SD[sample(.N, min(.N, 400L))], by = .(cell_type, condition)]$cell_id
  small <- subset(seu, cells = keep)
  rm(seu)
  gc()
  saveRDS(small, cache, compress = FALSE)
}

DefaultAssay(small) <- "RNA"
stopifnot("umap" %in% names(small@reductions))
Idents(small) <- "cell_type"

message("Drawing candidate DotPlot")
pdot <- DotPlot(small, features = candidates, group.by = "cell_type", assay = "RNA") +
  RotatedAxis() +
  scale_color_gradient2(low = "#2563EB", mid = "#F8FAFC", high = "#B91C1C", midpoint = 0) +
  labs(title = "Cell-type localization of conditional candidates",
       subtitle = "Balanced visualization subset; dot size is percent detected and color is scaled mean expression",
       x = NULL, y = NULL, color = "Scaled mean", size = "% detected") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"))
save_gg(pdot, "Fig2D_candidate_snRNA_DotPlot.png", 9.5, 5.8)

message("Drawing candidate UMAP FeaturePlots")
pfeature <- FeaturePlot(
  small, features = candidates, reduction = "umap", order = TRUE,
  min.cutoff = "q05", max.cutoff = "q95", ncol = 3,
  cols = c("grey90", "#B91C1C"), raster = TRUE
) + plot_annotation(
  title = "UMAP localization of conditional candidates",
  subtitle = "Expression display only; no cell-level hypothesis test"
)
save_gg(pfeature, "Fig2E_candidate_snRNA_FeaturePlot.png", 11.5, 4.6)

message("Drawing descriptive condition-split violin plots")
fd <- as.data.table(FetchData(small, vars = c(candidates, "cell_type", "condition")),
                    keep.rownames = "cell_id")
long <- melt(fd, id.vars = c("cell_id", "cell_type", "condition"),
             measure.vars = candidates, variable.name = "symbol", value.name = "log_normalized_expression")
write_tsv(long[, .(
  n_cells = .N,
  mean_expression = mean(log_normalized_expression),
  median_expression = median(log_normalized_expression),
  percent_detected = 100 * mean(log_normalized_expression > 0)
), by = .(symbol, cell_type, condition)], "Step10_candidate_snRNA_descriptive_expression.tsv")

pviolin <- ggplot(long, aes(cell_type, log_normalized_expression, fill = condition)) +
  geom_violin(scale = "width", trim = TRUE, linewidth = 0.2, alpha = 0.65,
              position = position_dodge(width = 0.8)) +
  facet_wrap(~symbol, ncol = 1, scales = "free_y") +
  labs(title = "Descriptive snRNA expression by cell type and condition",
       subtitle = "Balanced cells for visualization only; inference uses animal-level pseudobulk (HC n=3, SD n=3)",
       x = NULL, y = "Log-normalized expression", fill = "Condition") +
  theme_bw(base_size = 8.5) +
  theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 40, hjust = 1),
        legend.position = "top")
save_gg(pviolin, "Fig2F_candidate_snRNA_ViolinPlot_descriptive.png", 11.5, 9)

write_session_snapshot("Step10_candidate_snrna_visualization_sessionInfo.txt")
message("Candidate snRNA visualizations complete")
