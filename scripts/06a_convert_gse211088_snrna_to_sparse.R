#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages({
  library(Matrix)
  library(AnnotationDbi)
  library(org.Mm.eg.db)
})

dataset <- "GSE211088"
meta <- read_sample_contract(dataset)
meta <- meta[grepl("snRNA", assay)]
stopifnot(nrow(meta) == 6L, sum(meta$condition == "Control") == 3L, sum(meta$condition == "SD") == 3L)

zip_file <- file.path(project_root, "data", "raw", "GSE211088_snRNA_txt.zip")
extract_dir <- proc_path("GSE211088_snRNA_extract")
dir.create(extract_dir, recursive = TRUE, showWarnings = FALSE)
out_dir <- proc_path("GSE211088_snRNA_sparse_samples")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

read_dense_text_as_sparse <- function(path, sample_key, block_n = 250L) {
  message("[", sample_key, "] streaming dense text matrix in blocks of ", block_n, " genes")
  con <- file(path, open = "rt", encoding = "UTF-8", blocking = TRUE)
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1L, warn = FALSE)
  if (length(header) != 1L) stop("Missing header in ", path)
  barcodes <- scan(text = header, what = character(), quiet = TRUE, quote = "\"")
  if (!length(barcodes) || anyDuplicated(barcodes)) stop("Invalid or duplicated barcode header in ", path)
  prefixed_barcodes <- paste(sample_key, barcodes, sep = "_")

  i_list <- list()
  j_list <- list()
  x_list <- list()
  gene_ids <- character()
  row_offset <- 0L
  block_index <- 0L
  repeat {
    lines <- readLines(con, n = block_n, warn = FALSE)
    if (!length(lines)) break
    block_index <- block_index + 1L
    block <- fread(
      text = paste(lines, collapse = "\n"), header = FALSE, sep = " ", quote = "\"",
      showProgress = FALSE, data.table = TRUE
    )
    if (ncol(block) != length(barcodes) + 1L) {
      stop("Parsed column count mismatch in ", sample_key, " block ", block_index,
           ": expected ", length(barcodes) + 1L, ", observed ", ncol(block))
    }
    ids <- as.character(block[[1L]])
    values <- as.matrix(block[, -1L, with = FALSE])
    storage.mode(values) <- "integer"
    nz <- which(values != 0L, arr.ind = TRUE)
    if (nrow(nz)) {
      i_list[[block_index]] <- as.integer(nz[, 1L] + row_offset)
      j_list[[block_index]] <- as.integer(nz[, 2L])
      x_list[[block_index]] <- as.numeric(values[nz])
    } else {
      i_list[[block_index]] <- integer()
      j_list[[block_index]] <- integer()
      x_list[[block_index]] <- numeric()
    }
    gene_ids <- c(gene_ids, ids)
    row_offset <- row_offset + length(ids)
    if (block_index %% 25L == 0L) {
      message("[", sample_key, "] parsed ", row_offset, " gene rows")
    }
    rm(block, values, nz, lines)
    gc(FALSE)
  }
  close(con)
  on.exit(NULL, add = FALSE)
  if (!length(gene_ids) || anyDuplicated(gene_ids)) stop("Missing or duplicated gene IDs in ", sample_key)
  mat <- sparseMatrix(
    i = unlist(i_list, use.names = FALSE),
    j = unlist(j_list, use.names = FALSE),
    x = unlist(x_list, use.names = FALSE),
    dims = c(length(gene_ids), length(barcodes)),
    dimnames = list(gene_ids, prefixed_barcodes),
    giveCsparse = TRUE
  )
  list(counts = mat, raw_gene_ids = gene_ids, barcodes = barcodes)
}

build_gene_collapse <- function(raw_gene_ids) {
  base_id <- sub("\\..*$", "", raw_gene_ids)
  map <- as.data.table(AnnotationDbi::select(
    org.Mm.eg.db, keys = unique(base_id), keytype = "ENSEMBL", columns = c("SYMBOL", "ENTREZID")
  ))
  map <- unique(map[!is.na(SYMBOL) & nzchar(SYMBOL), .(ENSEMBL, SYMBOL, ENTREZID)])
  card <- map[, .(n_symbols = uniqueN(SYMBOL)), by = ENSEMBL]
  map <- map[ENSEMBL %in% card[n_symbols == 1L, ENSEMBL]]
  map <- map[order(ENSEMBL, is.na(ENTREZID), ENTREZID), .SD[1], by = ENSEMBL]
  rows <- data.table(raw_row = seq_along(raw_gene_ids), ensembl_original = raw_gene_ids, ENSEMBL = base_id)
  rows <- merge(rows, map, by = "ENSEMBL", all.x = TRUE, sort = FALSE)
  setorder(rows, raw_row)
  keep <- !is.na(rows$SYMBOL) & nzchar(rows$SYMBOL)
  symbols <- sort(unique(rows$SYMBOL[keep]))
  collapse_matrix <- sparseMatrix(
    i = match(rows$SYMBOL[keep], symbols), j = rows$raw_row[keep], x = 1,
    dims = c(length(symbols), length(raw_gene_ids)),
    dimnames = list(symbols, raw_gene_ids)
  )
  audit <- data.table(
    dataset = dataset,
    metric = c("input_gene_rows", "mapped_unambiguous_gene_rows", "unmapped_or_ambiguous_gene_rows", "output_unique_symbols"),
    n = c(length(raw_gene_ids), sum(keep), sum(!keep), length(symbols))
  )
  list(matrix = collapse_matrix, row_mapping = rows, audit = audit)
}

reference_gene_ids <- NULL
gene_collapse <- NULL
conversion_qc <- list()
for (idx in seq_len(nrow(meta))) {
  sample_key <- meta$sample_key[idx]
  entry <- meta$source_file[idx]
  output_file <- file.path(out_dir, paste0(sample_key, "_counts_symbols.rds"))
  if (file.exists(output_file)) {
    message("[", sample_key, "] sparse RDS already exists; validating and skipping conversion")
    old <- readRDS(output_file)
    if (!inherits(old$counts, "sparseMatrix") || old$sample_key != sample_key) stop("Invalid cached sparse sample: ", output_file)
    conversion_qc[[sample_key]] <- old$conversion_qc
    rm(old)
    gc(FALSE)
    next
  }
  txt_file <- file.path(extract_dir, entry)
  if (!file.exists(txt_file)) {
    message("[", sample_key, "] extracting ", entry, " from official ZIP")
    status <- system2("tar", c("-xf", shQuote(zip_file), "-C", shQuote(extract_dir), shQuote(entry)))
    if (!identical(status, 0L) || !file.exists(txt_file)) stop("Extraction failed for ", entry)
  }
  parsed <- read_dense_text_as_sparse(txt_file, sample_key)
  if (is.null(reference_gene_ids)) {
    reference_gene_ids <- parsed$raw_gene_ids
    gene_collapse <- build_gene_collapse(reference_gene_ids)
    write_tsv(gene_collapse$audit, "GSE211088_snRNA_annotation_audit.tsv")
    fwrite(gene_collapse$row_mapping, proc_path("GSE211088_snRNA_Ensembl_mapping.tsv.gz"), sep = "\t", quote = FALSE, na = "NA")
  } else if (!identical(reference_gene_ids, parsed$raw_gene_ids)) {
    stop("Gene row order differs across GSE211088 snRNA sample matrices")
  }
  message("[", sample_key, "] collapsing unambiguous Ensembl rows to current mouse symbols")
  counts_symbols <- gene_collapse$matrix %*% parsed$counts
  counts_symbols <- as(counts_symbols, "dgCMatrix")
  conversion_row <- data.table(
    sample_key = sample_key,
    condition = meta$condition[idx],
    raw_genes = nrow(parsed$counts),
    symbol_genes = nrow(counts_symbols),
    nuclei = ncol(counts_symbols),
    nonzero_entries = length(counts_symbols@x),
    total_UMIs = sum(counts_symbols),
    median_UMIs = median(Matrix::colSums(counts_symbols)),
    median_detected_genes = median(Matrix::colSums(counts_symbols > 0))
  )
  saveRDS(
    list(counts = counts_symbols, sample_key = sample_key, condition = meta$condition[idx],
         gsm = meta$gsm[idx], source_file = entry, mapping_provenance = meta$mapping_provenance[idx],
         conversion_qc = conversion_row),
    output_file, compress = FALSE
  )
  conversion_qc[[sample_key]] <- conversion_row
  # The extracted 1.9-GB text file is a disposable derivative inside the project.
  if (file.exists(txt_file)) unlink(txt_file, force = TRUE)
  rm(parsed, counts_symbols)
  gc()
}

conversion_qc_dt <- rbindlist(conversion_qc, fill = TRUE)
setorder(conversion_qc_dt, condition, sample_key)
write_tsv(conversion_qc_dt, "GSE211088_snRNA_sparse_conversion_QC.tsv")
write_session_snapshot("GSE211088_snRNA_sparse_conversion_sessionInfo.txt")
message("GSE211088 snRNA sparse conversion complete for ", nrow(conversion_qc_dt), " biological samples")

