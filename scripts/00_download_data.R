set.seed(2026)

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
raw_dir <- file.path(project_root, "data", "raw")
metadata_dir <- file.path(project_root, "data", "metadata")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

files <- data.frame(
  dataset = c(
    "GSE166831", "GSE166831",
    "GSE33302", "GSE33302", "GSE33302",
    "GSE211088", "GSE211088", "GSE211088",
    "GSE109315", "GSE109315", "GSE109315", "GSE109315",
    "GSE275205", "GSE275205"
  ),
  category = c(
    "expression", "metadata",
    "expression", "metadata", "platform_annotation",
    "bulk_expression", "snRNA_expression", "metadata",
    "mPFC_expression", "vHPC_expression", "BNST_expression", "metadata",
    "scRNA_expression", "metadata"
  ),
  filename = c(
    "GSE166831_counts_all.csv.gz", "GSE166831_family.soft.gz",
    "GSE33302_RAW.tar", "GSE33302_family.soft.gz", "GPL1261.annot.gz",
    "GSE211088_RNAseq_gene.txt.gz", "GSE211088_snRNA_txt.zip", "GSE211088_family.soft.gz",
    "GSE109315_mPFC_counts_logCPM.txt.gz", "GSE109315_vHPC_counts_logCPM.txt.gz",
    "GSE109315_BNST_counts_logCPM.txt.gz", "GSE109315_family.soft.gz",
    "GSE275205_RAW.tar", "GSE275205_family.soft.gz"
  ),
  url = c(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166831/suppl/GSE166831_counts_all.csv.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE166nnn/GSE166831/soft/GSE166831_family.soft.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33302/suppl/GSE33302_RAW.tar",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE33nnn/GSE33302/soft/GSE33302_family.soft.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL1nnn/GPL1261/annot/GPL1261.annot.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/GSE211088/suppl/GSE211088_RNAseq_gene.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/GSE211088/suppl/GSE211088_snRNA_txt.zip",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE211nnn/GSE211088/soft/GSE211088_family.soft.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109315/suppl/GSE109315_mPFC_counts_logCPM.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109315/suppl/GSE109315_vHPC_counts_logCPM.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109315/suppl/GSE109315_BNST_counts_logCPM.txt.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109315/soft/GSE109315_family.soft.gz",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275205/suppl/GSE275205_RAW.tar",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275205/soft/GSE275205_family.soft.gz"
  ),
  stringsAsFactors = FALSE
)

download_one <- function(url, destination) {
  if (file.exists(destination) && file.info(destination)$size > 0) {
    message("Using existing file: ", basename(destination))
    return(invisible(destination))
  }

  partial <- paste0(destination, ".part")
  args <- c(
    "--fail", "--location", "--retry", "5", "--retry-delay", "3",
    "--continue-at", "-", "--output", partial, url
  )
  status <- system2("curl.exe", args = args)
  if (!identical(status, 0L) || !file.exists(partial) || file.info(partial)$size == 0) {
    stop("Download failed or produced an empty file: ", url)
  }
  if (!file.rename(partial, destination)) {
    stop("Could not atomically rename completed download: ", partial)
  }
  invisible(destination)
}

for (i in seq_len(nrow(files))) {
  download_one(files$url[i], file.path(raw_dir, files$filename[i]))
}

if (!requireNamespace("digest", quietly = TRUE)) {
  stop("The digest package is required to calculate SHA-256 checksums")
}

paths <- file.path(raw_dir, files$filename)
files$bytes <- file.info(paths)$size
files$sha256 <- vapply(paths, digest::digest, character(1), file = TRUE, algo = "sha256", serialize = FALSE)
files$downloaded_at <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")

data.table::fwrite(files, file.path(metadata_dir, "download_manifest.tsv"), sep = "\t")
message("Downloaded and hashed ", nrow(files), " official GEO files")
