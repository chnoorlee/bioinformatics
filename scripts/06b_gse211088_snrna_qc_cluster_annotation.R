#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
  library(Seurat)
  library(patchwork)
})

dataset <- "GSE211088"
meta <- read_sample_contract(dataset)
meta <- meta[grepl("snRNA", assay)]
stopifnot(nrow(meta) == 6L)
sparse_dir <- proc_path("GSE211088_snRNA_sparse_samples")
filtered_dir <- proc_path("GSE211088_snRNA_QC_filtered_samples")
dir.create(filtered_dir, recursive = TRUE, showWarnings = FALSE)

upper_mad_cut <- function(x) {
  cutoff <- median(x, na.rm = TRUE) + 3 * mad(x, na.rm = TRUE)
  if (!is.finite(cutoff) || cutoff <= median(x, na.rm = TRUE)) Inf else cutoff
}

cell_qc_all <- list()
sample_qc_all <- list()
for (i in seq_len(nrow(meta))) {
  sample_key <- meta$sample_key[i]
  input_file <- file.path(sparse_dir, paste0(sample_key, "_counts_symbols.rds"))
  output_file <- file.path(filtered_dir, paste0(sample_key, "_QC_singlet_counts.rds"))
  if (!file.exists(input_file)) stop("Missing sparse input: ", input_file)
  if (file.exists(output_file)) {
    message("[", sample_key, "] validated QC/singlet cache found; reusing")
    cached <- readRDS(output_file)
    if (!inherits(cached$counts, "sparseMatrix") || cached$sample_key != sample_key) stop("Invalid QC cache: ", output_file)
    cell_qc_all[[sample_key]] <- cached$cell_qc
    sample_qc_all[[sample_key]] <- cached$sample_qc
    rm(cached)
    gc(FALSE)
    next
  }
  message("[", sample_key, "] sample-wise QC and scDblFinder")
  obj <- readRDS(input_file)
  counts <- obj$counts
  n_count <- Matrix::colSums(counts)
  n_feature <- Matrix::colSums(counts > 0)
  mt_rows <- grepl("^mt-", rownames(counts), ignore.case = TRUE)
  percent_mt <- if (any(mt_rows)) 100 * Matrix::colSums(counts[mt_rows, , drop = FALSE]) / pmax(n_count, 1) else rep(0, ncol(counts))
  count_upper <- upper_mad_cut(n_count)
  feature_upper <- upper_mad_cut(n_feature)
  base_keep <- n_feature >= 200 & percent_mt < 5 & n_count <= count_upper & n_feature <= feature_upper
  if (sum(base_keep) < 100L) stop(sample_key, " has too few nuclei after basic QC: ", sum(base_keep))

  sce <- SingleCellExperiment(list(counts = counts[, base_keep, drop = FALSE]))
  set.seed(2026)
  sce <- scDblFinder(sce, BPPARAM = SerialParam(RNGseed = 2026))
  dbl_class <- rep("not_tested_basic_QC_fail", ncol(counts))
  dbl_score <- rep(NA_real_, ncol(counts))
  dbl_class[base_keep] <- as.character(colData(sce)$scDblFinder.class)
  dbl_score[base_keep] <- as.numeric(colData(sce)$scDblFinder.score)
  final_keep <- base_keep & dbl_class == "singlet"
  filtered_counts <- counts[, final_keep, drop = FALSE]

  cell_qc <- data.table(
    cell_id = colnames(counts), sample_key = sample_key, condition = meta$condition[i],
    nCount_RNA = n_count, nFeature_RNA = n_feature, percent_mt = percent_mt,
    count_upper_cutoff = count_upper, feature_upper_cutoff = feature_upper,
    basic_QC_pass = base_keep, scDblFinder_score = dbl_score,
    scDblFinder_class = dbl_class, final_singlet_keep = final_keep
  )
  sample_qc <- data.table(
    sample_key = sample_key, condition = meta$condition[i], input_nuclei = ncol(counts),
    basic_QC_pass = sum(base_keep), doublets_removed = sum(base_keep & dbl_class == "doublet"),
    final_singlets = sum(final_keep), retention_fraction = mean(final_keep),
    median_UMI_final = median(n_count[final_keep]), median_features_final = median(n_feature[final_keep]),
    median_percent_mt_final = median(percent_mt[final_keep]), count_upper_cutoff = count_upper,
    feature_upper_cutoff = feature_upper
  )
  saveRDS(
    list(counts = filtered_counts, sample_key = sample_key, condition = meta$condition[i],
         gsm = meta$gsm[i], cell_qc = cell_qc, sample_qc = sample_qc),
    output_file, compress = FALSE
  )
  cell_qc_all[[sample_key]] <- cell_qc
  sample_qc_all[[sample_key]] <- sample_qc
  rm(obj, counts, sce, filtered_counts)
  gc()
}

cell_qc_dt <- rbindlist(cell_qc_all)
sample_qc_dt <- rbindlist(sample_qc_all)
write_tsv(cell_qc_dt, "GSE211088_snRNA_cell_QC.tsv.gz")
write_tsv(sample_qc_dt, "GSE211088_snRNA_sample_QC_summary.tsv")

p_qc <- ggplot(cell_qc_dt[final_singlet_keep == TRUE], aes(nFeature_RNA, nCount_RNA, color = condition)) +
  geom_point(size = 0.15, alpha = 0.25) + facet_wrap(~sample_key, scales = "free") +
  scale_x_log10() + scale_y_log10() +
  labs(title = "GSE211088 snRNA-seq: retained nuclei QC", x = "Detected genes", y = "UMIs", color = "Group") +
  theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"))
save_gg(p_qc, "Step6_GSE211088_snRNA_QC_scatter.png", 10, 7)

message("Merging QC-retained singlets across six biological samples")
filtered <- lapply(meta$sample_key, function(s) readRDS(file.path(filtered_dir, paste0(s, "_QC_singlet_counts.rds"))))
names(filtered) <- meta$sample_key
gene_orders <- lapply(filtered, function(z) rownames(z$counts))
if (!all(vapply(gene_orders[-1L], identical, logical(1), gene_orders[[1L]]))) stop("Filtered sample gene order mismatch")
counts_all <- do.call(cbind, lapply(filtered, `[[`, "counts"))
cell_meta <- rbindlist(lapply(filtered, function(z) data.table(
  cell_id = colnames(z$counts), sample_key = z$sample_key, condition = z$condition
)))
cell_meta_df <- as.data.frame(cell_meta)
rownames(cell_meta_df) <- cell_meta_df$cell_id

seu <- CreateSeuratObject(counts = counts_all, meta.data = cell_meta_df, project = "GSE211088_snRNA", min.cells = 3, min.features = 0)
set.seed(2026)
seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, features = VariableFeatures(seu), npcs = 30, seed.use = 2026, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.4, algorithm = 1, random.seed = 2026, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:30, n.neighbors = 30, min.dist = 0.3, seed.use = 2026, verbose = FALSE)

marker_sets <- list(
  Excitatory_neuron = c("Slc17a7", "Camk2a", "Satb2", "Cux1", "Cux2", "Tbr1"),
  Inhibitory_neuron = c("Gad1", "Gad2", "Slc6a1", "Slc32a1"),
  Astrocyte = c("Aqp4", "Aldoc", "Slc1a3", "Slc1a2", "Gfap"),
  Oligodendrocyte = c("Mbp", "Plp1", "Mog", "Mag", "Mal"),
  OPC = c("Pdgfra", "Cspg4", "Olig1", "Olig2", "Vcan"),
  Microglia = c("C1qa", "C1qb", "C1qc", "P2ry12", "Tmem119", "Cx3cr1"),
  Endothelial = c("Cldn5", "Pecam1", "Kdr", "Esam", "Emcn"),
  Pericyte = c("Rgs5", "Pdgfrb", "Cspg4", "Des", "Acta2"),
  VLMC = c("Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum"),
  Ependymal = c("Foxj1", "Pifo", "Rsph1", "Dynlrb2")
)
marker_table <- rbindlist(lapply(names(marker_sets), function(ct) data.table(
  cell_type = ct, gene = marker_sets[[ct]],
  source = "Canonical mouse brain cell-class marker panel; literature citations documented in final report",
  use = "Cluster annotation only; never used as biological replicates"
)))
marker_table[, detected_in_matrix := gene %in% rownames(seu)]
write_tsv(marker_table, "GSE211088_snRNA_cell_type_marker_panel.tsv")

marker_genes <- unique(unlist(marker_sets))
marker_genes <- intersect(marker_genes, rownames(seu))
avg <- AverageExpression(seu, assays = "RNA", features = marker_genes, group.by = "seurat_clusters", layer = "data", verbose = FALSE)$RNA
avg_z <- t(scale(t(as.matrix(avg))))
avg_z[!is.finite(avg_z)] <- 0
cluster_scores <- rbindlist(lapply(names(marker_sets), function(ct) {
  genes <- intersect(marker_sets[[ct]], rownames(avg_z))
  data.table(cluster = sub("^g(?=[0-9]+$)", "", colnames(avg_z), perl = TRUE), cell_type = ct,
             marker_score = if (length(genes)) colMeans(avg_z[genes, , drop = FALSE]) else NA_real_,
             detected_marker_count = length(genes))
}))
cluster_assign <- cluster_scores[order(cluster, -marker_score), .SD[1], by = cluster]
second_scores <- cluster_scores[order(cluster, -marker_score), .SD[2], by = cluster]
cluster_assign[, second_best_score := second_scores$marker_score]
cluster_assign[, score_margin := marker_score - second_best_score]
# The automatic z-score winner is only a first pass. A balanced per-cluster marker
# audit (scripts/06b1_*) showed that low-score neuronal clusters were spuriously
# assigned as ependymal because Foxj1/Pifo were nearly absent in every cluster.
# Freeze the broad-class labels from concordant canonical markers and top markers.
manual_annotation <- data.table(
  cluster = as.character(0:22),
  cell_type = c(
    "Excitatory_neuron", "Excitatory_neuron", "Inhibitory_neuron", "Excitatory_neuron",
    "Inhibitory_neuron", "Excitatory_neuron", "Excitatory_neuron", "Inhibitory_neuron",
    "Excitatory_neuron", "Endothelial", "Inhibitory_neuron", "VLMC_perivascular",
    "Excitatory_neuron", "Inhibitory_neuron", "Excitatory_neuron", "Excitatory_neuron",
    "Excitatory_neuron", "Astrocyte", "OPC", "Excitatory_neuron",
    "Cholinergic_neuron", "Excitatory_neuron", "Oligodendrocyte"
  ),
  key_markers = c(
    "Ptprd;Cdh12;Nrg1", "Nrgn;Homer1;Snap25", "Kcnc2;Sox6;Gad1;Gad2",
    "Pex5l;Hcn1;Tafa1", "Rarb;Rgs9;Meis2;Gad2", "Camk2a;Ryr2;Snap25",
    "Foxp2;Tle4;Hs3st4", "Adarb2;Erbb4;Dlx6os1;Gad2", "Slc17a7;Camk2a;Car10",
    "Flt1;Robo4;Slco1a4;Cldn5", "Tac1;Gpr88;Gad2;Slc32a1",
    "Prdm6;Bnc2;Eya2;Dcn", "Cux2;Nectin3;Camk2a", "Gad1;Gad2;Slc32a1",
    "Slc17a7;Camk2a;Lmo3", "Ntng2;Nr4a2;Slc17a7", "Slc17a7;Hs3st4;Camk2a",
    "Gja1;Slc1a3;Slc1a2;Aqp4", "Pdgfra;Gpr17;Sox10;Bcas1", "Pex5l;Tox;Slc17a7",
    "Chat;Slc5a7;Lhx8", "Slc17a7;Grp;Grik1", "Mag;Mal;Opalin;Plp1"
  ),
  annotation_method = "Manual broad-class review of balanced-cluster top markers plus canonical marker averages"
)
cluster_assign <- merge(
  manual_annotation,
  cluster_assign[, .(cluster, automatic_best = cell_type, automatic_best_score = marker_score,
                     automatic_second_score = second_best_score, automatic_score_margin = score_margin)],
  by = "cluster", all.x = TRUE, sort = FALSE
)
cluster_assign[, cluster_order := as.integer(cluster)]
setorder(cluster_assign, cluster_order)
setNames(cluster_assign$cell_type, cluster_assign$cluster) -> cluster_to_type
seu$cell_type <- unname(cluster_to_type[as.character(Idents(seu))])
if (anyNA(seu$cell_type)) stop("Some clusters were not assigned a cell type")
write_tsv(cluster_scores, "GSE211088_snRNA_cluster_celltype_scores.tsv")
write_tsv(cluster_assign, "GSE211088_snRNA_cluster_annotation.tsv")

cell_counts <- as.data.table(seu@meta.data, keep.rownames = "cell_id")[, .N, by = .(sample_key, condition, seurat_clusters, cell_type)]
write_tsv(cell_counts, "GSE211088_snRNA_cell_counts_by_sample_cluster_type.tsv")

p_type <- DimPlot(seu, reduction = "umap", group.by = "cell_type", label = TRUE, repel = TRUE, raster = TRUE) +
  ggtitle("GSE211088 snRNA-seq: canonical cell classes") + theme(plot.title = element_text(face = "bold"))
p_sample <- DimPlot(seu, reduction = "umap", group.by = "sample_key", raster = TRUE) +
  ggtitle("Biological samples")
p_condition <- DimPlot(seu, reduction = "umap", group.by = "condition", raster = TRUE) +
  ggtitle("Experimental condition")
save_gg(p_type, "Step6_GSE211088_snRNA_UMAP_cell_types.png", 9, 6.8)
save_gg(p_sample + p_condition, "Step6_GSE211088_snRNA_UMAP_sample_condition.png", 12, 5.8)

dot_features <- unique(unlist(marker_sets[c("Excitatory_neuron", "Inhibitory_neuron", "Astrocyte", "Oligodendrocyte", "OPC", "Microglia", "Endothelial", "Pericyte")]))
dot_features <- intersect(dot_features, rownames(seu))
p_dot <- DotPlot(seu, features = dot_features, group.by = "cell_type", dot.scale = 6) +
  RotatedAxis() + labs(title = "Canonical marker expression by assigned cell class", x = NULL, y = NULL) +
  theme_bw(base_size = 8) + theme(plot.title = element_text(face = "bold"))
save_gg(p_dot, "Step6_GSE211088_snRNA_cell_type_marker_dotplot.png", 13, 6.5)

saveRDS(seu, proc_path("GSE211088_snRNA_annotated_seurat.rds"), compress = FALSE)
write_session_snapshot("GSE211088_snRNA_QC_annotation_sessionInfo.txt")
message("GSE211088 snRNA QC/annotation complete: ", ncol(seu), " retained nuclei; ",
        length(unique(seu$seurat_clusters)), " clusters; ", length(unique(seu$cell_type)), " assigned cell classes")
