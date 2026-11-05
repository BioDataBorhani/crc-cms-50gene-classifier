# =============================================================================
# data-raw/download_public_inputs.R
# =============================================================================
#
# Retrieves the publicly downloadable inputs listed in data-raw/manifest.csv.
#
# This script fetches SOURCE FILES ONLY. All preprocessing, filtering and
# normalisation happens in the analysis sections.
#
# Inputs marked retrieval = "manual" in the manifest cannot be fetched without
# credentials or a portal cart (Synapse, GDC). They are reported at the end
# with their landing pages, and the pipeline will stop with a clear message if
# one is missing.
#
# Run:  Rscript data-raw/download_public_inputs.R
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  stop("Install GEOquery before running this script.", call. = FALSE)
}

GEO_DIR <- data_path("geo")
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(GEO_DIR, recursive = TRUE, showWarnings = FALSE)

options(download.file.method = "libcurl", timeout = max(3600, getOption("timeout")))

manifest <- read.csv(file.path(PROJECT_ROOT, "data-raw", "manifest.csv"),
                     stringsAsFactors = FALSE)

stopifnot(nrow(manifest) > 0,
          all(c("file", "download_url", "retrieval", "landing_page") %in%
                names(manifest)))


# -----------------------------------------------------------------------------
# 1. GEO series
# -----------------------------------------------------------------------------
# GEOquery caches into destdir, so a second run is a no-op. Every script that
# touches GEO uses this same directory - Section 6.2, Section 6.3, Section 9.2
# and Section 7.11 - so a series is downloaded once.

geo_ids <- c("GSE39582", "GSE37892", "GSE14333", "GSE86562")

for (id in geo_ids) {
  message("GEO series: ", id)
  GEOquery::getGEO(GEO = id, GSEMatrix = TRUE, destdir = GEO_DIR)
}

# GSE86562 ships its counts as a supplementary .xlsx rather than in the series
# matrix. Section 6.3 looks for it under Data/geo/GSE86562, so it is fetched to
# the same place here.
supp_dir <- file.path(GEO_DIR, "GSE86562")

if (!dir.exists(supp_dir) ||
    !length(list.files(supp_dir, pattern = "\\.xlsx$", recursive = TRUE))) {
  message("GSE86562 supplementary files")
  GEOquery::getGEOSuppFiles("GSE86562", baseDir = GEO_DIR)
} else {
  message("GSE86562 supplementary files already present")
}


# -----------------------------------------------------------------------------
# 2. Direct downloads
# -----------------------------------------------------------------------------

auto <- manifest[manifest$retrieval == "auto" &
                   nzchar(manifest$download_url), , drop = FALSE]

fetch_one <- function(name, url) {
  gz   <- grepl("\\.gz($|\\?)", url)
  dest <- data_path(name)

  if (file.exists(dest) && file.size(dest) > 0) {
    message("Already present: ", name)
    return(invisible(TRUE))
  }

  tmp <- if (gz) paste0(dest, ".gz") else dest
  message("Downloading: ", name)

  ok <- tryCatch({
    utils::download.file(url, destfile = tmp, mode = "wb", quiet = FALSE)
    TRUE
  }, error = function(e) {
    warning("Download failed for ", name, ": ", conditionMessage(e),
            call. = FALSE)
    FALSE
  })

  if (!ok) return(invisible(FALSE))

  if (gz) {
    message("  decompressing")
    con_in  <- gzfile(tmp, "rb")
    con_out <- file(dest, "wb")
    on.exit({ close(con_in); close(con_out) }, add = TRUE)
    repeat {
      chunk <- readBin(con_in, "raw", 8e7)
      if (!length(chunk)) break
      writeBin(chunk, con_out)
    }
  }

  if (!file.exists(dest) || file.size(dest) == 0) {
    warning("Empty or missing after download: ", name, call. = FALSE)
    return(invisible(FALSE))
  }

  message("  done (", round(file.size(dest) / 1024^2, 1), " MB)")
  invisible(TRUE)
}

results <- vapply(seq_len(nrow(auto)), function(i) {
  isTRUE(fetch_one(auto$file[i], auto$download_url[i]))
}, logical(1))


# -----------------------------------------------------------------------------
# 3. Report what still has to be fetched by hand
# -----------------------------------------------------------------------------

manual <- manifest[manifest$retrieval == "manual", , drop = FALSE]
missing_manual <- manual[!file.exists(data_path(manual$file)), , drop = FALSE]

cat("\n", strrep("-", 74), "\n", sep = "")
cat("Automatic downloads: ", sum(results), " of ", length(results),
    " succeeded\n", sep = "")

if (nrow(missing_manual)) {
  cat("\nStill required, and not automatically retrievable:\n\n")
  for (i in seq_len(nrow(missing_manual))) {
    cat("  ", missing_manual$file[i], "\n", sep = "")
    cat("      source : ", missing_manual$source[i],
        if (nzchar(missing_manual$accession[i]))
          paste0(" (", missing_manual$accession[i], ")") else "", "\n", sep = "")
    if (nzchar(missing_manual$landing_page[i]))
      cat("      from   : ", missing_manual$landing_page[i], "\n", sep = "")
    cat("      place in: ", DATA_DIR, "\n\n", sep = "")
  }
  cat("See data-raw/manifest.csv for the expected dimensions of each file.\n")
} else {
  cat("\nAll manifest inputs are present in ", DATA_DIR, ".\n", sep = "")
}

cat(strrep("-", 74), "\n")
cat("Source files only. Preprocessing is performed by analysis/01-09.\n")
