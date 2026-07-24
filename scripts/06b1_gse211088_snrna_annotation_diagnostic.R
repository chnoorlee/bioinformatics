#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Seurat)
  library(data.table)
})

seu <- readRDS(proc_path("GSE211088_snRNA_annotated_seurat.rds"))
marker_features <- c(
  "Slc17a7", "Camk2a", "Satb2", "Cux1", "Cux2", "Tbr1", "Gad1", "Gad2", "Slc6a1", "Slc32a1",
  "Aqp4", "Aldoc", "Slc1a3", "Slc1a2", "Gfap", "Mbp", "Plp1", "Mog", "Mag", "Mal",
  "Pdgfra", "Cspg4", "Olig1", "Olig2", "Vcan", "C1qa", "C1qb", "C1qc", "P2ry12", "Tmem119", "Cx3cr1",
  "Cldn5", "Pecam1", "Kdr", "Esam", "Emcn", "Rgs5", "Pdgfrb", "Des", "Acta2",
  "Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum", "Foxj1", "Pifo", "Rsph1", "Dynlrb2"
)
marker_features <- intersect(marker_features, rownames(seu))
avg <- AverageExpression(seu, assays = "RNA", features = marker_features,
                         group.by = "seurat_clusters", layer = "data", verbose = FALSE)$RNA
colnames(avg) <- sub("^g(?=[0-9]+$)", "", colnames(avg), perl = TRUE)
avg_dt <- as.data.table(as.matrix(avg), keep.rownames = "gene")
write_tsv(avg_dt, "GSE211088_snRNA_cluster_canonical_marker_average.tsv")

set.seed(2026)
cells_by_cluster <- split(colnames(seu), as.character(seu$seurat_clusters))
diagnostic_cells <- unlist(lapply(cells_by_cluster, function(z) sample(z, min(length(z), 500L))), use.names = FALSE)
diagnostic <- subset(seu, cells = diagnostic_cells)
Idents(diagnostic) <- "seurat_clusters"
markers <- FindAllMarkers(
  diagnostic, only.pos = TRUE, test.use = "wilcox", min.pct = 0.15,
  logfc.threshold = 0.25, return.thresh = 0.05, verbose = FALSE
)
markers <- as.data.table(markers)
setorder(markers, cluster, p_val_adj, -avg_log2FC)
write_tsv(markers, "GSE211088_snRNA_annotation_diagnostic_markers_all.tsv")
write_tsv(markers[, head(.SD, 20L), by = cluster], "GSE211088_snRNA_annotation_diagnostic_top20_markers.tsv")

p <- DotPlot(seu, features = marker_features, group.by = "seurat_clusters", dot.scale = 5) +
  RotatedAxis() + labs(title = "GSE211088 snRNA-seq: canonical markers by unsupervised cluster", x = NULL, y = "Cluster") +
  theme_bw(base_size = 7) + theme(plot.title = element_text(face = "bold"))
save_gg(p, "Step6_GSE211088_snRNA_cluster_marker_diagnostic.png", 14, 9)
write_session_snapshot("GSE211088_snRNA_annotation_diagnostic_sessionInfo.txt")
message("Annotation diagnostic complete on ", length(diagnostic_cells), " balanced nuclei")

