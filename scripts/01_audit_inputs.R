set.seed(2026)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
lib_dir <- file.path(project_root, ".Rlib")
if (dir.exists(lib_dir)) .libPaths(c(lib_dir, .libPaths()))

required <- c("data.table", "digest")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing packages: ", paste(missing, collapse = ", "))

raw_dir <- file.path(project_root, "data", "raw")
metadata_dir <- file.path(project_root, "data", "metadata")
tables_dir <- file.path(project_root, "results", "tables")
reports_dir <- file.path(project_root, "results", "reports")
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tables_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(reports_dir, recursive = TRUE, showWarnings = FALSE)

manifest_path <- file.path(metadata_dir, "download_manifest.tsv")
if (!file.exists(manifest_path)) stop("Run scripts/00_download_data.R first")
manifest <- data.table::fread(manifest_path, data.table = FALSE)

paths <- file.path(raw_dir, manifest$filename)
audit <- manifest[, c("dataset", "category", "filename", "url", "bytes", "sha256")]
audit$exists <- file.exists(paths)
audit$current_bytes <- ifelse(audit$exists, file.info(paths)$size, NA_real_)
audit$current_sha256 <- NA_character_
audit$current_sha256[audit$exists] <- vapply(
  paths[audit$exists], digest::digest, character(1), file = TRUE,
  algo = "sha256", serialize = FALSE
)
audit$size_matches <- audit$exists & audit$current_bytes == audit$bytes
audit$sha256_matches <- audit$exists & audit$current_sha256 == audit$sha256
data.table::fwrite(audit, file.path(tables_dir, "Step0_input_file_audit.tsv"), sep = "\t")
if (any(!audit$sha256_matches)) stop("One or more downloaded inputs failed SHA-256 verification")

parse_soft_samples <- function(path, dataset) {
  lines <- readLines(gzfile(path), warn = FALSE)
  starts <- grep("^\\^SAMPLE = ", lines)
  if (!length(starts)) return(data.frame())
  ends <- c(starts[-1] - 1L, length(lines))
  wanted <- c(
    title = "title",
    geo_accession = "geo_accession",
    source_name_ch1 = "source_name_ch1",
    organism_ch1 = "organism_ch1",
    characteristics_ch1 = "characteristics_ch1",
    description = "description",
    platform_id = "platform_id",
    molecule_ch1 = "molecule_ch1",
    extract_protocol_ch1 = "extract_protocol_ch1",
    data_processing = "data_processing",
    library_strategy = "library_strategy",
    library_source = "library_source",
    library_selection = "library_selection",
    supplementary_file = "supplementary_file"
  )

  rows <- lapply(seq_along(starts), function(i) {
    block <- lines[starts[i]:ends[i]]
    accession <- sub("^\\^SAMPLE = \\s*", "", block[1])
    out <- c(dataset = dataset, gsm = accession)
    for (nm in names(wanted)) {
      prefix <- paste0("^!Sample_", wanted[[nm]], "(_[0-9]+)? = ")
      vals <- sub(prefix, "", grep(prefix, block, value = TRUE))
      out[[nm]] <- if (length(vals)) paste(unique(vals), collapse = " | ") else NA_character_
    }
    as.data.frame(as.list(out), stringsAsFactors = FALSE)
  })
  data.table::rbindlist(rows, fill = TRUE, use.names = TRUE)
}

datasets <- c("GSE166831", "GSE33302", "GSE211088", "GSE109315", "GSE275205")
sample_tables <- lapply(
  datasets,
  function(id) parse_soft_samples(file.path(raw_dir, paste0(id, "_family.soft.gz")), id)
)
sample_meta <- data.table::rbindlist(sample_tables, fill = TRUE, use.names = TRUE)
data.table::fwrite(sample_meta, file.path(metadata_dir, "GEO_SOFT_sample_metadata_raw.tsv"), sep = "\t")

inspect_matrix <- function(path, dataset, role) {
  x <- data.table::fread(path, nrows = 5L, data.table = FALSE, check.names = FALSE)
  numeric_cols <- vapply(x, is.numeric, logical(1))
  numeric_values <- unlist(x[numeric_cols], use.names = FALSE)
  integer_like <- if (length(numeric_values)) {
    all(is.na(numeric_values) | abs(numeric_values - round(numeric_values)) < 1e-8)
  } else {
    NA
  }
  data.frame(
    dataset = dataset,
    role = role,
    container = basename(path),
    member = NA_character_,
    observed_columns = ncol(x),
    first_column = names(x)[1],
    first_columns = paste(head(names(x), 12), collapse = " | "),
    numeric_columns_in_preview = sum(numeric_cols),
    preview_integer_like = integer_like,
    stringsAsFactors = FALSE
  )
}

matrix_structure <- list(
  inspect_matrix(file.path(raw_dir, "GSE166831_counts_all.csv.gz"), "GSE166831", "bulk expression"),
  inspect_matrix(file.path(raw_dir, "GSE211088_RNAseq_gene.txt.gz"), "GSE211088", "bulk expression"),
  inspect_matrix(file.path(raw_dir, "GSE109315_mPFC_counts_logCPM.txt.gz"), "GSE109315", "mPFC logCPM"),
  inspect_matrix(file.path(raw_dir, "GSE109315_vHPC_counts_logCPM.txt.gz"), "GSE109315", "vHPC logCPM"),
  inspect_matrix(file.path(raw_dir, "GSE109315_BNST_counts_logCPM.txt.gz"), "GSE109315", "BNST logCPM")
)

gse33302_members <- utils::untar(file.path(raw_dir, "GSE33302_RAW.tar"), list = TRUE)
matrix_structure[[length(matrix_structure) + 1L]] <- data.frame(
  dataset = "GSE33302", role = "raw CEL", container = "GSE33302_RAW.tar",
  member = paste(gse33302_members, collapse = " | "),
  observed_columns = length(gse33302_members), first_column = NA_character_,
  first_columns = paste(head(gse33302_members, 12), collapse = " | "),
  numeric_columns_in_preview = NA_integer_, preview_integer_like = NA,
  stringsAsFactors = FALSE
)

zip_path <- file.path(raw_dir, "GSE211088_snRNA_txt.zip")
zip_members <- utils::unzip(zip_path, list = TRUE)

read_first_lines_binary <- function(connection, n_lines = 2L, chunk_size = 1024L * 1024L) {
  buffer <- raw()
  repeat {
    chunk <- readBin(connection, what = "raw", n = chunk_size)
    if (!length(chunk)) break
    buffer <- c(buffer, chunk)
    if (sum(buffer == as.raw(0x0A)) >= n_lines) break
  }
  newline_positions <- which(buffer == as.raw(0x0A))
  if (!length(newline_positions)) return(rawToChar(buffer))
  end <- newline_positions[min(n_lines, length(newline_positions))]
  text <- rawToChar(buffer[seq_len(end)])
  sub("\\n$", "", strsplit(text, "\\r?\\n", perl = TRUE)[[1]])
}

for (member in zip_members$Name) {
  con <- unz(zip_path, member, open = "rb")
  preview <- tryCatch(read_first_lines_binary(con, n_lines = 2L), finally = close(con))
  split_whitespace_fields <- function(line) {
    if (!length(line) || !nzchar(line)) return(character())
    fields <- strsplit(trimws(line), "[[:space:]]+", perl = TRUE)[[1]]
    sub('^"(.*)"$', "\\1", fields)
  }
  first_fields <- if (length(preview)) split_whitespace_fields(preview[1]) else character()
  second_fields <- if (length(preview) > 1L) split_whitespace_fields(preview[2]) else character()
  matrix_structure[[length(matrix_structure) + 1L]] <- data.frame(
    dataset = "GSE211088", role = "snRNA UMI matrix",
    container = basename(zip_path), member = member,
    observed_columns = length(first_fields),
    first_column = if (length(first_fields)) first_fields[1] else NA_character_,
    first_columns = paste(head(first_fields, 12), collapse = " | "),
    numeric_columns_in_preview = max(0L, length(second_fields) - 1L),
    preview_integer_like = if (length(second_fields) > 1L) {
      vals <- suppressWarnings(as.numeric(head(second_fields[-1], 1000)))
      all(is.na(vals) | abs(vals - round(vals)) < 1e-8)
    } else NA,
    stringsAsFactors = FALSE
  )
}

gse275205_members <- utils::untar(file.path(raw_dir, "GSE275205_RAW.tar"), list = TRUE)
matrix_structure[[length(matrix_structure) + 1L]] <- data.frame(
  dataset = "GSE275205", role = "10x scRNA matrices", container = "GSE275205_RAW.tar",
  member = paste(gse275205_members, collapse = " | "),
  observed_columns = length(unique(sub("_.*", "", gse275205_members))),
  first_column = NA_character_, first_columns = paste(head(gse275205_members, 12), collapse = " | "),
  numeric_columns_in_preview = NA_integer_, preview_integer_like = TRUE,
  stringsAsFactors = FALSE
)

matrix_structure <- data.table::rbindlist(matrix_structure, fill = TRUE, use.names = TRUE)
data.table::fwrite(matrix_structure, file.path(tables_dir, "Step0_matrix_structure.tsv"), sep = "\t")

sample_counts <- as.data.frame(table(sample_meta$dataset), stringsAsFactors = FALSE)
names(sample_counts) <- c("dataset", "soft_sample_count")
summary_table <- merge(
  data.frame(
    dataset = datasets,
    planned_role = c(
      "SD bulk discovery", "SD bulk discovery", "SD bulk + snRNA cell localization",
      "stress-susceptibility validation", "microglia intervention support"
    ),
    species = "Mus musculus",
    primary_data_type = c("raw counts", "raw CEL", "bulk matrix + snRNA UMI", "author logCPM", "10x scRNA counts"),
    requires_preprocessing = c("DESeq2", "RMA + limma", "matrix audit + bulk method; snRNA QC/pseudobulk", "limma", "scRNA QC/pseudobulk"),
    stringsAsFactors = FALSE
  ),
  sample_counts,
  by = "dataset",
  all.x = TRUE,
  sort = FALSE
)
data.table::fwrite(summary_table, file.path(tables_dir, "Step0_data_QC_summary.tsv"), sep = "\t")

report <- c(
  "# Step 0：五数据集输入质检（自动审计）",
  "",
  paste0("生成时间：", format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
  "",
  "## 自动检查结果",
  "",
  paste0("- 官方输入文件：", nrow(audit), " 个，SHA-256 校验通过：", sum(audit$sha256_matches), " 个。"),
  paste0("- GEO SOFT 中共解析样本：", nrow(sample_meta), " 个。"),
  paste0("- GSE33302 原始 CEL：", length(gse33302_members), " 个。"),
  paste0("- GSE211088 单核矩阵：", nrow(zip_members), " 个样本文件。"),
  paste0("- GSE275205 10x 原始矩阵：", length(unique(sub("_.*", "", gse275205_members))), " 个样本。"),
  "",
  "## 说明",
  "",
  "本报告只证明文件完整性和原始结构。组别、脑区、品系及生物学重复将在下一步依据 SOFT 字段和矩阵列名建立人工可审计的冻结样本合同；在合同冻结前不运行差异分析。"
)
writeLines(report, file.path(reports_dir, "Step0_input_audit.md"), useBytes = TRUE)

message("Step 0 automated input audit complete")
