# =============================================================================
# data-raw/verify_inputs.R - presence and integrity of every input
# =============================================================================
#
# Checks that every file in data-raw/manifest.csv is present, records its
# SHA-256 in data-raw/checksums.sha256 on first run, and compares against that
# record on every later run.
#
# Run this once after assembling Data/, and again whenever an input is
# replaced. A changed checksum on a raw input means the analysis is no longer
# operating on the data the manuscript reports.
#
# Run:  Rscript data-raw/verify_inputs.R
#       Rscript data-raw/verify_inputs.R --write   (re-record baseline)
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))

args  <- commandArgs(trailingOnly = TRUE)
write_baseline <- "--write" %in% args

if (!requireNamespace("digest", quietly = TRUE)) {
  stop("Install the 'digest' package to verify input checksums.", call. = FALSE)
}

manifest <- read.csv(file.path(PROJECT_ROOT, "data-raw", "manifest.csv"),
                     stringsAsFactors = FALSE)
baseline_file <- file.path(PROJECT_ROOT, "data-raw", "checksums.sha256")

# GEO series are directories handled by GEOquery, not single files.
is_file_entry <- !grepl("^GSE[0-9]+$", manifest$file)
entries <- manifest[is_file_entry, , drop = FALSE]

rows <- lapply(seq_len(nrow(entries)), function(i) {
  f <- entries$file[i]
  p <- data_path(f)
  if (!file.exists(p)) {
    return(data.frame(file = f, status = "MISSING", size_mb = NA_real_,
                      sha256 = NA_character_, stringsAsFactors = FALSE))
  }
  data.frame(file = f, status = "present",
             size_mb = round(file.size(p) / 1024^2, 1),
             sha256 = digest::digest(p, algo = "sha256", file = TRUE),
             stringsAsFactors = FALSE)
})
state <- do.call(rbind, rows)

cat("\n", strrep("=", 78), "\n", sep = "")
cat("INPUT VERIFICATION\n")
cat(strrep("=", 78), "\n\n", sep = "")
print(state[, c("file", "status", "size_mb")], row.names = FALSE)

n_missing <- sum(state$status == "MISSING")

if (write_baseline) {
  ok <- state[state$status == "present", c("sha256", "file")]
  writeLines(sprintf("%s  %s", ok$sha256, ok$file), baseline_file)
  cat("\nBaseline written: ", baseline_file, " (", nrow(ok), " file(s))\n",
      sep = "")
} else if (file.exists(baseline_file)) {
  base <- read.table(baseline_file, col.names = c("sha256", "file"),
                     stringsAsFactors = FALSE)
  cmp <- merge(base, state[, c("file", "sha256")], by = "file",
               suffixes = c("_expected", "_observed"), all.x = TRUE)
  cmp$agrees <- !is.na(cmp$sha256_observed) &
    cmp$sha256_expected == cmp$sha256_observed

  cat("\nChecksums: ", sum(cmp$agrees), " of ", nrow(cmp), " agree\n", sep = "")
  if (any(!cmp$agrees)) {
    cat("\nCHANGED OR ABSENT SINCE THE BASELINE:\n")
    print(cmp[!cmp$agrees, c("file", "sha256_expected", "sha256_observed")],
          row.names = FALSE)
    stop("Raw inputs differ from the recorded baseline. The analysis would ",
         "not be operating on the data the manuscript reports.", call. = FALSE)
  }
} else {
  cat("\nNo baseline recorded yet. Run with --write to create\n  ",
      baseline_file, "\n", sep = "")
}

if (n_missing) {
  cat("\n")
  stop(n_missing, " manifest input(s) missing from ", DATA_DIR,
       ".\nRun data-raw/download_public_inputs.R, then obtain the ",
       "manual entries listed there.", call. = FALSE)
}

cat("\nAll manifest inputs present.\n")
