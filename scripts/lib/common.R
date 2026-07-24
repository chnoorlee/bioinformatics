options(stringsAsFactors = FALSE)
set.seed(2026)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
project_lib <- file.path(project_root, ".Rlib")
if (dir.exists(project_lib)) .libPaths(c(project_lib, .libPaths()))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

dir.create(file.path(project_root, "data", "processed"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "results", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "results", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "results", "reports"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "results", "qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(project_root, "logs"), recursive = TRUE, showWarnings = FALSE)

fig_path <- function(name) file.path(project_root, "results", "figures", name)
tab_path <- function(name) file.path(project_root, "results", "tables", name)
proc_path <- function(name) file.path(project_root, "data", "processed", name)

save_gg <- function(plot, filename, width = 7, height = 5) {
  ggsave(
    filename = fig_path(filename), plot = plot,
    width = width, height = height, units = "in", dpi = 300,
    bg = "white"
  )
}

open_png <- function(filename, width = 7, height = 5) {
  png(
    fig_path(filename), width = width, height = height, units = "in",
    res = 300, type = "cairo", bg = "white"
  )
}

write_tsv <- function(x, filename) {
  fwrite(as.data.table(x), tab_path(filename), sep = "\t", quote = FALSE, na = "NA")
}

read_sample_contract <- function(dataset, role_pattern = NULL) {
  x <- fread(file.path(project_root, "data", "metadata", "sample_contract_frozen.tsv"))
  requested_dataset <- dataset
  x <- x[x$dataset == requested_dataset & x$analysis_include == TRUE]
  if (!is.null(role_pattern)) x <- x[grepl(role_pattern, analysis_role, ignore.case = TRUE)]
  x[]
}

assert_identical_set <- function(observed, expected, label) {
  if (!setequal(observed, expected)) {
    stop(
      label, " mismatch. Missing: ", paste(setdiff(expected, observed), collapse = ", "),
      "; extra: ", paste(setdiff(observed, expected), collapse = ", ")
    )
  }
}

map_mouse_ensembl_counts <- function(counts, ensembl_ids) {
  stopifnot(nrow(counts) == length(ensembl_ids))
  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Mm.eg.db)
  })
  base_id <- sub("\\..*$", "", as.character(ensembl_ids))
  keys <- unique(base_id[nzchar(base_id)])
  map <- AnnotationDbi::select(
    org.Mm.eg.db, keys = keys, keytype = "ENSEMBL",
    columns = c("SYMBOL", "ENTREZID")
  )
  map <- as.data.table(map)[!is.na(SYMBOL) & nzchar(SYMBOL)]
  unique_pairs <- unique(map[, .(ENSEMBL, SYMBOL, ENTREZID)])
  cardinality <- unique_pairs[, .(n_symbols = uniqueN(SYMBOL)), by = ENSEMBL]
  unambiguous <- cardinality[n_symbols == 1, ENSEMBL]
  map1 <- unique_pairs[ENSEMBL %in% unambiguous]
  map1 <- map1[order(ENSEMBL, is.na(ENTREZID), ENTREZID), .SD[1], by = ENSEMBL]
  row_map <- data.table(row_index = seq_along(base_id), ensembl_original = ensembl_ids, ENSEMBL = base_id)
  row_map <- merge(row_map, map1, by = "ENSEMBL", all.x = TRUE, sort = FALSE)
  setorder(row_map, row_index)
  keep <- !is.na(row_map$SYMBOL) & nzchar(row_map$SYMBOL)
  kept_counts <- as.matrix(counts[row_map$row_index[keep], , drop = FALSE])
  storage.mode(kept_counts) <- "numeric"
  symbols <- row_map$SYMBOL[keep]
  collapsed <- rowsum(kept_counts, group = symbols, reorder = TRUE)
  gene_map <- unique(row_map[keep, .(symbol = SYMBOL, entrez_id = ENTREZID)])
  gene_map <- gene_map[order(symbol, is.na(entrez_id), entrez_id), .SD[1], by = symbol]
  audit <- data.table(
    metric = c(
      "input_rows", "unique_ensembl_ids", "mapped_rows_unambiguous",
      "unmapped_or_ambiguous_rows", "output_unique_symbols"
    ),
    n = c(
      length(ensembl_ids), uniqueN(base_id), sum(keep), sum(!keep), nrow(collapsed)
    )
  )
  list(counts = collapsed, mapping = gene_map, row_mapping = row_map, audit = audit)
}

map_mouse_ensembl_expression <- function(expression, ensembl_ids) {
  stopifnot(nrow(expression) == length(ensembl_ids))
  suppressPackageStartupMessages({
    library(AnnotationDbi)
    library(org.Mm.eg.db)
    library(limma)
  })
  base_id <- sub("\\..*$", "", as.character(ensembl_ids))
  keys <- unique(base_id[nzchar(base_id)])
  map <- as.data.table(AnnotationDbi::select(
    org.Mm.eg.db, keys = keys, keytype = "ENSEMBL",
    columns = c("SYMBOL", "ENTREZID")
  ))
  map <- unique(map[!is.na(SYMBOL) & nzchar(SYMBOL), .(ENSEMBL, SYMBOL, ENTREZID)])
  cardinality <- map[, .(n_symbols = uniqueN(SYMBOL)), by = ENSEMBL]
  map <- map[ENSEMBL %in% cardinality[n_symbols == 1, ENSEMBL]]
  map <- map[order(ENSEMBL, is.na(ENTREZID), ENTREZID), .SD[1], by = ENSEMBL]
  row_map <- data.table(row_index = seq_along(base_id), ensembl_original = ensembl_ids, ENSEMBL = base_id)
  row_map <- merge(row_map, map, by = "ENSEMBL", all.x = TRUE, sort = FALSE)
  setorder(row_map, row_index)
  keep <- !is.na(row_map$SYMBOL) & nzchar(row_map$SYMBOL)
  annotated <- as.matrix(expression[row_map$row_index[keep], , drop = FALSE])
  storage.mode(annotated) <- "numeric"
  collapsed <- limma::avereps(annotated, ID = row_map$SYMBOL[keep])
  gene_map <- unique(row_map[keep, .(symbol = SYMBOL, entrez_id = ENTREZID)])
  gene_map <- gene_map[order(symbol, is.na(entrez_id), entrez_id), .SD[1], by = symbol]
  audit <- data.table(
    metric = c("input_rows", "unique_ensembl_ids", "mapped_rows_unambiguous",
               "unmapped_or_ambiguous_rows", "output_unique_symbols"),
    n = c(length(ensembl_ids), uniqueN(base_id), sum(keep), sum(!keep), nrow(collapsed))
  )
  list(expression = collapsed, mapping = gene_map, row_mapping = row_map, audit = audit)
}

sample_qc_metrics <- function(expr, metadata, dataset, scale = "log_expression") {
  stopifnot(all(colnames(expr) == metadata$sample_key))
  detected <- colSums(expr > 0, na.rm = TRUE)
  libraries <- colSums(pmax(expr, 0), na.rm = TRUE)
  cors <- suppressWarnings(cor(expr, method = "pearson", use = "pairwise.complete.obs"))
  median_cor <- apply(cors, 2, function(z) median(z[names(z) != names(which.max(z))], na.rm = TRUE))
  # Recompute without relying on diagonal position after any duplicated labels.
  median_cor <- vapply(seq_len(ncol(cors)), function(i) median(cors[-i, i], na.rm = TRUE), numeric(1))
  z <- t(scale(t(expr)))
  z[!is.finite(z)] <- 0
  pc <- prcomp(t(z), center = TRUE, scale. = FALSE)
  npc <- min(5L, ncol(pc$x))
  pcd <- sqrt(rowSums(pc$x[, seq_len(npc), drop = FALSE]^2))
  low_cor_cut <- median(median_cor, na.rm = TRUE) - 3 * mad(median_cor, constant = 1, na.rm = TRUE)
  high_pc_cut <- median(pcd, na.rm = TRUE) + 3 * mad(pcd, constant = 1, na.rm = TRUE)
  data.table(
    dataset = dataset,
    sample_key = metadata$sample_key,
    condition = metadata$condition,
    batch = metadata$batch,
    library_sum = libraries,
    detected_features = detected,
    median_sample_correlation = median_cor,
    pca_distance_first5 = pcd,
    low_correlation_flag = median_cor < low_cor_cut,
    high_pca_distance_flag = pcd > high_pc_cut,
    any_outlier_flag = (median_cor < low_cor_cut) | (pcd > high_pc_cut),
    expression_scale = scale
  )
}

plot_pca <- function(expr, metadata, dataset, filename) {
  v <- apply(expr, 1, var, na.rm = TRUE)
  use <- order(v, decreasing = TRUE)[seq_len(min(5000L, sum(is.finite(v) & v > 0)))]
  pc <- prcomp(t(expr[use, , drop = FALSE]), center = TRUE, scale. = TRUE)
  ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  d <- data.table(
    sample_key = rownames(pc$x), PC1 = pc$x[, 1], PC2 = pc$x[, 2]
  )
  d <- merge(d, metadata[, .(sample_key, condition, batch)], by = "sample_key", sort = FALSE)
  p <- ggplot(d, aes(PC1, PC2, color = condition, label = sample_key)) +
    geom_point(size = 3) +
    ggrepel::geom_text_repel(size = 2.7, max.overlaps = Inf) +
    labs(
      title = paste0(dataset, ": sample-level PCA"),
      x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
      color = "Group"
    ) +
    theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"))
  save_gg(p, filename, 7.2, 5.5)
  invisible(d)
}

plot_sample_correlation <- function(expr, metadata, dataset, filename) {
  suppressPackageStartupMessages(library(pheatmap))
  ann <- data.frame(Group = metadata$condition, row.names = metadata$sample_key)
  if (any(!is.na(metadata$batch))) ann$Batch <- metadata$batch
  cor_mat <- cor(expr, method = "pearson", use = "pairwise.complete.obs")
  open_png(filename, 7.3, 6.7)
  pheatmap(
    cor_mat, annotation_col = ann, annotation_row = ann,
    main = paste0(dataset, ": sample correlation"), border_color = NA
  )
  dev.off()
}

plot_sample_dendrogram <- function(expr, metadata, dataset, filename) {
  cors <- cor(expr, use = "pairwise.complete.obs")
  hc <- hclust(as.dist(1 - cors), method = "average")
  labels <- paste(metadata$sample_key, metadata$condition, sep = " | ")
  hc$labels <- labels[match(hc$labels, metadata$sample_key)]
  open_png(filename, 8.5, 5.5)
  plot(hc, main = paste0(dataset, ": sample clustering"), xlab = "", sub = "")
  dev.off()
}

plot_library_metrics <- function(qc, dataset, filename) {
  d <- melt(
    copy(qc),
    id.vars = c("sample_key", "condition"),
    measure.vars = c("library_sum", "detected_features"),
    variable.name = "metric", value.name = "value"
  )
  d[, metric := factor(metric, levels = c("library_sum", "detected_features"),
                       labels = c("Library size / expression sum", "Detected features"))]
  p <- ggplot(d, aes(reorder(sample_key, value), value, fill = condition)) +
    geom_col() + coord_flip() + facet_wrap(~metric, scales = "free_x") +
    labs(title = paste0(dataset, ": sample-level QC metrics"), x = NULL, y = NULL, fill = "Group") +
    theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
  save_gg(p, filename, 8.2, 6.4)
}

add_deg_status <- function(tab, fdr_cut = 0.05, lfc_cut = 0.25) {
  x <- as.data.table(tab)
  x[, significant := !is.na(FDR) & FDR < fdr_cut & abs(log2FC) >= lfc_cut]
  x[, direction := fifelse(significant & log2FC > 0, "Up",
                           fifelse(significant & log2FC < 0, "Down", "Not significant"))]
  x[]
}

plot_volcano <- function(tab, dataset, filename, fdr_cut = 0.05, lfc_cut = 0.25) {
  d <- copy(as.data.table(tab))
  d[, neglog10_fdr := -log10(pmax(FDR, .Machine$double.xmin))]
  d[, plot_group := factor(direction, levels = c("Down", "Not significant", "Up"))]
  labs <- d[significant == TRUE][order(FDR, -abs(log2FC))][seq_len(min(.N, 10L))]
  p <- ggplot(d, aes(log2FC, neglog10_fdr, color = plot_group)) +
    geom_point(size = 1.15, alpha = 0.65) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = 2, linewidth = 0.35) +
    geom_hline(yintercept = -log10(fdr_cut), linetype = 2, linewidth = 0.35) +
    ggrepel::geom_text_repel(data = labs, aes(label = symbol), size = 2.7, max.overlaps = Inf) +
    scale_color_manual(values = c(Down = "#2B6CB0", `Not significant` = "grey75", Up = "#C53030"), drop = FALSE) +
    labs(
      title = paste0(dataset, ": SD versus control"),
      subtitle = "BH-FDR < 0.05 and |log2FC| >= 0.25",
      x = "log2 fold change", y = expression(-log[10]("BH-FDR")), color = NULL
    ) + theme_bw(base_size = 11) +
    theme(plot.title = element_text(face = "bold"), legend.position = "top")
  save_gg(p, filename, 7.2, 5.6)
}

plot_deg_heatmap <- function(expr, de, metadata, dataset, filename, n = 50L) {
  suppressPackageStartupMessages(library(pheatmap))
  sig <- de[significant == TRUE][order(FDR, -abs(log2FC))]
  selected <- intersect(head(sig$symbol, n), rownames(expr))
  if (length(selected) < 2L) {
    selected <- intersect(head(de[order(PValue)]$symbol, n), rownames(expr))
    subtitle <- "Top genes by nominal P value (fewer than 2 threshold DEGs)"
  } else {
    subtitle <- paste0("Top ", length(selected), " threshold DEGs by BH-FDR")
  }
  ann <- data.frame(Group = metadata$condition, row.names = metadata$sample_key)
  if (any(!is.na(metadata$batch))) ann$Batch <- metadata$batch
  mat <- expr[selected, , drop = FALSE]
  mat <- t(scale(t(mat)))
  mat[!is.finite(mat)] <- 0
  open_png(filename, 7.4, max(5.5, 0.12 * n + 2.5))
  pheatmap(
    mat, annotation_col = ann, show_rownames = TRUE,
    fontsize_row = 6, border_color = NA,
    main = paste0(dataset, ": expression heatmap\n", subtitle)
  )
  dev.off()
}

write_deg_summary <- function(de, dataset, tested_n, input_n, filename) {
  out <- data.table(
    dataset = dataset,
    input_features = input_n,
    tested_genes = tested_n,
    upregulated = sum(de$direction == "Up", na.rm = TRUE),
    downregulated = sum(de$direction == "Down", na.rm = TRUE),
    total_deg = sum(de$significant, na.rm = TRUE),
    fdr_threshold = 0.05,
    abs_log2fc_threshold = 0.25
  )
  write_tsv(out, filename)
  out
}

write_session_snapshot <- function(filename) {
  con <- file(file.path(project_root, "logs", filename), open = "wt", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines(capture.output(sessionInfo()), con)
}
