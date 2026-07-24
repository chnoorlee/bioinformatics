#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Matrix)
  library(Seurat)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
  library(UCell)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
  library(patchwork)
})

dataset <- "GSE275205"
meta <- read_sample_contract(dataset)
stopifnot(nrow(meta) == 8L, all(meta[, .N, by = .(condition, intervention)]$N == 2L))
tenx_dir <- proc_path("GSE275205_10x")
if (length(list.files(tenx_dir, pattern = "matrix.mtx.gz$")) != 8L) {
  dir.create(tenx_dir, recursive = TRUE, showWarnings = FALSE)
  utils::untar(file.path(project_root, "data", "raw", "GSE275205_RAW.tar"), exdir = tenx_dir)
}
filtered_dir <- proc_path("GSE275205_QC_filtered_samples")
dir.create(filtered_dir, recursive = TRUE, showWarnings = FALSE)

build_collapse <- function(ids) {
  map <- as.data.table(AnnotationDbi::select(org.Mm.eg.db, keys = unique(ids), keytype = "ENSEMBL", columns = c("SYMBOL", "ENTREZID")))
  map <- unique(map[!is.na(SYMBOL) & nzchar(SYMBOL), .(ENSEMBL, SYMBOL, ENTREZID)])
  card <- map[, .(n_symbols = uniqueN(SYMBOL)), by = ENSEMBL]
  map <- map[ENSEMBL %in% card[n_symbols == 1L, ENSEMBL]]
  map <- map[order(ENSEMBL, is.na(ENTREZID), ENTREZID), .SD[1], by = ENSEMBL]
  rows <- data.table(raw_row = seq_along(ids), ENSEMBL = ids)
  rows <- merge(rows, map, by = "ENSEMBL", all.x = TRUE, sort = FALSE)
  setorder(rows, raw_row)
  keep <- !is.na(rows$SYMBOL) & nzchar(rows$SYMBOL)
  symbols <- sort(unique(rows$SYMBOL[keep]))
  collapse <- sparseMatrix(i = match(rows$SYMBOL[keep], symbols), j = rows$raw_row[keep], x = 1,
                           dims = c(length(symbols), length(ids)), dimnames = list(symbols, ids))
  list(matrix = collapse, mapping = rows,
       audit = data.table(dataset = dataset,
                          metric = c("input_10x_features", "mapped_unambiguous_features", "unmapped_or_ambiguous_features", "output_unique_symbols"),
                          n = c(length(ids), sum(keep), sum(!keep), length(symbols))))
}

upper_cut <- function(x) {
  z <- median(x) + 3 * mad(x)
  if (!is.finite(z) || z <= median(x)) Inf else z
}

gene_collapse <- NULL
reference_ids <- NULL
filtered <- list()
cell_qc_list <- list()
sample_qc_list <- list()
for (i in seq_len(nrow(meta))) {
  gsm <- meta$gsm[i]
  key <- meta$sample_key[i]
  prefix <- file.path(tenx_dir, paste0(gsm, "_", key, "_"))
  cache <- file.path(filtered_dir, paste0(key, "_QC_singlet_counts.rds"))
  if (file.exists(cache)) {
    z <- readRDS(cache)
    filtered[[key]] <- z
    cell_qc_list[[key]] <- z$cell_qc
    sample_qc_list[[key]] <- z$sample_qc
    next
  }
  message("[", key, "] reading 10x matrix and applying sample-wise QC")
  raw <- ReadMtx(
    mtx = paste0(prefix, "matrix.mtx.gz"),
    cells = paste0(prefix, "barcodes.tsv.gz"),
    features = paste0(prefix, "features.tsv.gz"),
    feature.column = 1, cell.column = 1, unique.features = FALSE
  )
  if (is.null(reference_ids)) {
    reference_ids <- rownames(raw)
    gene_collapse <- build_collapse(reference_ids)
    write_tsv(gene_collapse$audit, "GSE275205_scRNA_annotation_audit.tsv")
    fwrite(gene_collapse$mapping, proc_path("GSE275205_scRNA_Ensembl_mapping.tsv.gz"), sep = "\t", quote = FALSE, na = "NA")
  } else if (!identical(reference_ids, rownames(raw))) stop("10x feature order differs across samples")
  counts <- as(gene_collapse$matrix %*% raw, "dgCMatrix")
  colnames(counts) <- paste(key, colnames(counts), sep = "_")
  n_count <- Matrix::colSums(counts)
  n_feature <- Matrix::colSums(counts > 0)
  mt <- grepl("^mt-", rownames(counts), ignore.case = TRUE)
  pct_mt <- 100 * Matrix::colSums(counts[mt, , drop = FALSE]) / pmax(n_count, 1)
  count_upper <- upper_cut(n_count)
  feature_upper <- upper_cut(n_feature)
  base_keep <- n_feature >= 200 & pct_mt < 15 & n_count <= count_upper & n_feature <= feature_upper
  sce <- SingleCellExperiment(list(counts = counts[, base_keep, drop = FALSE]))
  set.seed(2026)
  sce <- scDblFinder(sce, BPPARAM = SerialParam(RNGseed = 2026))
  dclass <- rep("not_tested_basic_QC_fail", ncol(counts))
  dscore <- rep(NA_real_, ncol(counts))
  dclass[base_keep] <- as.character(colData(sce)$scDblFinder.class)
  dscore[base_keep] <- as.numeric(colData(sce)$scDblFinder.score)
  final_keep <- base_keep & dclass == "singlet"
  cell_qc <- data.table(
    cell_id = colnames(counts), sample_key = key, condition = meta$condition[i], intervention = meta$intervention[i], cohort = meta$cohort[i],
    nCount_RNA = n_count, nFeature_RNA = n_feature, percent_mt = pct_mt,
    basic_QC_pass = base_keep, scDblFinder_score = dscore, scDblFinder_class = dclass, final_singlet_keep = final_keep
  )
  sample_qc <- data.table(
    sample_key = key, gsm = gsm, condition = meta$condition[i], intervention = meta$intervention[i], cohort = meta$cohort[i],
    input_cells = ncol(counts), basic_QC_pass = sum(base_keep), doublets_removed = sum(base_keep & dclass == "doublet"),
    final_singlets = sum(final_keep), retention_fraction = mean(final_keep), median_UMI_final = median(n_count[final_keep]),
    median_features_final = median(n_feature[final_keep]), median_percent_mt_final = median(pct_mt[final_keep]),
    count_upper_cutoff = count_upper, feature_upper_cutoff = feature_upper
  )
  z <- list(counts = counts[, final_keep, drop = FALSE], sample_key = key, condition = meta$condition[i],
            intervention = meta$intervention[i], cohort = meta$cohort[i], cell_qc = cell_qc, sample_qc = sample_qc)
  saveRDS(z, cache, compress = FALSE)
  filtered[[key]] <- z
  cell_qc_list[[key]] <- cell_qc
  sample_qc_list[[key]] <- sample_qc
  rm(raw, counts, sce, z)
  gc()
}

cell_qc <- rbindlist(cell_qc_list)
sample_qc <- rbindlist(sample_qc_list)
write_tsv(cell_qc, "GSE275205_scRNA_cell_QC.tsv.gz")
write_tsv(sample_qc, "GSE275205_scRNA_sample_QC_summary.tsv")

counts_all <- do.call(cbind, lapply(filtered, `[[`, "counts"))
cell_meta <- rbindlist(lapply(filtered, function(z) data.table(
  cell_id = colnames(z$counts), sample_key = z$sample_key, condition = z$condition,
  intervention = z$intervention, cohort = z$cohort,
  experimental_group = paste(z$condition, z$intervention, sep = "_")
)))
cell_meta_df <- as.data.frame(cell_meta)
rownames(cell_meta_df) <- cell_meta_df$cell_id
seu <- CreateSeuratObject(counts = counts_all, meta.data = cell_meta_df, project = "GSE275205_scRNA", min.cells = 3, min.features = 0)
set.seed(2026)
seu <- NormalizeData(seu, verbose = FALSE)
seu <- FindVariableFeatures(seu, nfeatures = 3000, verbose = FALSE)
seu <- ScaleData(seu, features = VariableFeatures(seu), verbose = FALSE)
seu <- RunPCA(seu, npcs = 30, seed.use = 2026, verbose = FALSE)
seu <- FindNeighbors(seu, dims = 1:30, verbose = FALSE)
seu <- FindClusters(seu, resolution = 0.5, algorithm = 1, random.seed = 2026, verbose = FALSE)
seu <- RunUMAP(seu, dims = 1:30, seed.use = 2026, verbose = FALSE)

marker_sets <- list(
  Excitatory_neuron = c("Slc17a7", "Camk2a", "Satb2", "Tbr1"),
  Inhibitory_neuron = c("Gad1", "Gad2", "Slc6a1", "Slc32a1"),
  Astrocyte = c("Aqp4", "Aldoc", "Slc1a3", "Slc1a2", "Gfap"),
  Oligodendrocyte = c("Mbp", "Plp1", "Mog", "Mag", "Mal"),
  OPC = c("Pdgfra", "Cspg4", "Olig1", "Olig2", "Vcan"),
  Microglia = c("P2ry12", "Tmem119", "Cx3cr1", "Hexb", "C1qa", "C1qb", "C1qc"),
  Macrophage_monocyte = c("Lyz2", "Ccr2", "Ms4a7", "Itgam", "Fcgr1"),
  Endothelial = c("Cldn5", "Pecam1", "Kdr", "Esam", "Emcn"),
  Pericyte = c("Rgs5", "Pdgfrb", "Cspg4", "Des", "Acta2"),
  VLMC = c("Col1a1", "Col1a2", "Col3a1", "Dcn", "Lum"),
  Ependymal = c("Foxj1", "Pifo", "Rsph1", "Dynlrb2"),
  T_cell = c("Cd3d", "Cd3e", "Trac", "Lck"),
  B_cell = c("Cd79a", "Ms4a1", "Cd74", "Cd37")
)
marker_table <- rbindlist(lapply(names(marker_sets), function(ct) data.table(cell_type = ct, gene = marker_sets[[ct]])))
marker_table[, `:=`(detected_in_matrix = gene %in% rownames(seu),
                    source = "Canonical mouse brain and immune cell marker panel; literature citations documented in final report")]
write_tsv(marker_table, "GSE275205_scRNA_cell_type_marker_panel.tsv")
set.seed(2026)
seu <- AddModuleScore_UCell(seu, features = marker_sets, name = "_UCell", assay = "RNA", slot = "counts", ncores = 1)
score_cols <- paste0(names(marker_sets), "_UCell")
score_dt <- as.data.table(seu@meta.data)[, lapply(.SD, mean), by = seurat_clusters, .SDcols = score_cols]
score_long <- melt(score_dt, id.vars = "seurat_clusters", variable.name = "cell_type", value.name = "UCell_score")
score_long[, cell_type := sub("_UCell$", "", cell_type)]
assign <- score_long[order(seurat_clusters, -UCell_score), .SD[1], by = seurat_clusters]
second <- score_long[order(seurat_clusters, -UCell_score), .SD[2], by = seurat_clusters]
assign[, `:=`(second_score = second$UCell_score, score_margin = UCell_score - second$UCell_score)]
cluster_map <- setNames(assign$cell_type, assign$seurat_clusters)
seu$cell_type <- unname(cluster_map[as.character(seu$seurat_clusters)])
write_tsv(score_long, "GSE275205_scRNA_cluster_UCell_scores.tsv")
write_tsv(assign, "GSE275205_scRNA_cluster_annotation.tsv")
cell_counts <- as.data.table(seu@meta.data, keep.rownames = "cell_id")[, .N, by = .(sample_key, condition, intervention, cohort, seurat_clusters, cell_type)]
write_tsv(cell_counts, "GSE275205_scRNA_cell_counts_by_pool_cluster_type.tsv")

p_type <- DimPlot(seu, group.by = "cell_type", label = TRUE, repel = TRUE, raster = TRUE) + ggtitle("GSE275205: broad cell classes")
p_group <- DimPlot(seu, group.by = "experimental_group", raster = TRUE) + ggtitle("Experimental groups")
p_pool <- DimPlot(seu, group.by = "sample_key", raster = TRUE) + ggtitle("Independent pooled libraries")
save_gg(p_type, "Step7_GSE275205_UMAP_cell_types.png", 9, 6.8)
save_gg(p_group + p_pool, "Step7_GSE275205_UMAP_group_pool.png", 13, 5.8)
dot_genes <- intersect(unique(unlist(marker_sets)), rownames(seu))
p_dot <- DotPlot(seu, features = dot_genes, group.by = "cell_type", dot.scale = 6) + RotatedAxis() +
  labs(title = "GSE275205 canonical markers by assigned cell class", x = NULL, y = NULL) + theme_bw(base_size = 7)
save_gg(p_dot, "Step7_GSE275205_cell_type_marker_dotplot.png", 15, 7.5)

saveRDS(seu, proc_path("GSE275205_scRNA_annotated_seurat.rds"), compress = FALSE)
write_session_snapshot("GSE275205_scRNA_QC_annotation_sessionInfo.txt")
message("GSE275205 QC/annotation complete: ", ncol(seu), " singlets; ",
        length(unique(seu$seurat_clusters)), " clusters; ", length(unique(seu$cell_type)), " classes")

