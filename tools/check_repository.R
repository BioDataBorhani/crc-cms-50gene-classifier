# =============================================================================
# tools/check_repository.R - static checks over the whole repository
# =============================================================================
#
# Runs without any data and without executing a single analysis. Checks:
#
#   1. every script parses
#   2. the source is pure ASCII, so it is locale-independent
#   3. no script calls setwd(), and no absolute or machine-specific path
#      appears in any string literal
#   4. the save/load graph closes: every out/ file a script reads is written
#      by some script
#   5. no top-level block is duplicated within a script
#   6. the shared constants are defined once, in R/00_config.R
#
# Run:  Rscript tools/check_repository.R
# =============================================================================

root <- Sys.getenv("CRC_ROOT", unset = getwd())

SCAN <- c("analysis", "figures", "R", "tools", "data-raw")

files <- sort(unlist(lapply(SCAN, function(d) {
  list.files(file.path(root, d), pattern = "\\.R$",
             recursive = TRUE, full.names = TRUE)
}), use.names = FALSE))

files <- c(files, list.files(root, pattern = "\\.R$", full.names = TRUE))

rel <- function(p) {
  n <- nchar(root)
  ifelse(substr(p, 1L, n) == root, substring(p, n + 2L), p)
}

if (!length(files))
  stop("No R scripts found under ", root, ". Set CRC_ROOT or run from the ",
       "repository root.", call. = FALSE)

failures <- character()
note <- function(...) failures[[length(failures) + 1L]] <<- paste0(...)

cat(strrep("=", 78), "\n")
cat("REPOSITORY CHECK  (", length(files), " scripts)\n", sep = "")
cat(strrep("=", 78), "\n")


# -- 1. parse -----------------------------------------------------------------
parsed <- list()
for (f in files) {
  p <- tryCatch(parse(file = f, keep.source = FALSE),
                error = function(e) conditionMessage(e))
  if (is.character(p)) note("parse: ", rel(f), ": ", p) else parsed[[rel(f)]] <- p
}
cat("\n[1] parse                     ",
    length(parsed), "of", length(files), "scripts parse\n")


# -- 2. ASCII only ------------------------------------------------------------
non_ascii <- character()
for (f in files) {
  lines <- readLines(f, warn = FALSE)
  bad <- grep("[^\001-\177]", lines)
  if (length(bad)) non_ascii <- c(non_ascii, sprintf("%s:%s", rel(f),
                                                     paste(bad, collapse = ",")))
}
if (length(non_ascii)) note("non-ASCII source: ", paste(non_ascii, collapse = "; "))
cat("[2] ASCII-only source         ",
    length(files) - length(non_ascii), "of", length(files), "clean\n")


# -- 3. no setwd, no absolute paths -------------------------------------------
bad_paths <- character()
for (nm in names(parsed)) {
  acc <- character(); calls <- character()
  walk <- function(e) {
    if (is.character(e) && length(e) == 1L) { acc <<- c(acc, e); return(invisible()) }
    if (is.call(e)) {
      fn <- e[[1]]
      if (is.name(fn)) calls <<- c(calls, as.character(fn))
    }
    if (is.call(e) || is.pairlist(e) || is.expression(e))
      for (i in seq_along(e)) if (!is.null(e[[i]])) try(walk(e[[i]]), silent = TRUE)
  }
  for (e in parsed[[nm]]) try(walk(e), silent = TRUE)

  if ("setwd" %in% calls) bad_paths <- c(bad_paths, paste0(nm, ": setwd()"))
  abs <- acc[grepl("^(/|[A-Za-z]:[/\\\\]|~)", acc) & grepl("[/\\\\]", acc)]
  abs <- abs[!grepl("^[/]$", abs)]
  if (length(abs))
    bad_paths <- c(bad_paths, sprintf("%s: %s", nm, paste(unique(abs), collapse = ", ")))
}
if (length(bad_paths)) note("machine-specific path: ", paste(bad_paths, collapse = "; "))
cat("[3] no setwd / absolute paths ",
    if (length(bad_paths)) paste(length(bad_paths), "problem(s)") else "clean", "\n")


# -- 4. the save/load graph closes --------------------------------------------
READ  <- c("readRDS", "read.csv", "read.delim", "read.table", "readLines",
           "read_excel", "load", "file.exists")
WRITE <- c("saveRDS", "save", "write.csv", "write.table", "writeLines")
HELP  <- c("out_path", "table_path", "model_path", "log_path", "cache_path",
           "figure_path", "data_path")

io <- list()
for (nm in names(parsed)) {
  walk <- function(e, verb = NA_character_, helper = NA_character_) {
    if (is.call(e)) {
      fn <- e[[1]]
      f <- if (is.name(fn)) as.character(fn) else
        if (is.call(fn) && identical(as.character(fn[[1]]), "::"))
          as.character(fn[[3]]) else NA_character_
      if (!is.na(f) && f %in% c(READ, WRITE)) verb <- f
      if (!is.na(f) && f %in% HELP) helper <- f
      for (i in seq_along(e))
        if (!is.null(e[[i]])) try(walk(e[[i]], verb, helper), silent = TRUE)
    } else if (is.character(e) && length(e) == 1L &&
               !is.na(verb) && !is.na(helper)) {
      io[[length(io) + 1L]] <<- list(script = nm, verb = verb,
                                     helper = helper, path = e)
    }
  }
  for (e in parsed[[nm]]) try(walk(e), silent = TRUE)
}

tag <- function(x) paste0(x$helper, ":", x$path)
writes <- unique(vapply(Filter(function(x) x$verb %in% WRITE, io), tag, ""))
reads  <- unique(vapply(Filter(function(x) x$verb %in% READ, io), tag, ""))
derived_reads <- reads[!grepl("^data_path:", reads)]
orphans <- setdiff(derived_reads, writes)

if (length(orphans))
  note("read but never written: ", paste(sort(orphans), collapse = ", "))
cat("[4] save/load graph           ", length(writes), "written,",
    length(derived_reads), "read back,",
    if (length(orphans)) paste(length(orphans), "ORPHAN") else "0 orphans", "\n")


# -- 5. duplicated top-level expressions --------------------------------------
norm1 <- function(e) trimws(gsub("[[:space:]]+", " ",
                                 paste(deparse(e, width.cutoff = 500L),
                                       collapse = " ")))
# A single repeated idiom (set.seed, a print, the same subsetting line in two
# cohort blocks) is not duplication. Wholesale copy-paste of a section shows up
# as a RUN of consecutive expressions that all appeared earlier, so that is
# what this flags.
MIN_RUN <- 3L
dups <- character()
for (nm in names(parsed)) {
  v <- vapply(parsed[[nm]], norm1, character(1))
  seen <- character(); run <- 0L; worst <- 0L
  for (i in seq_along(v)) {
    if (v[i] %in% seen) { run <- run + 1L; worst <- max(worst, run) } else run <- 0L
    seen <- c(seen, v[i])
  }
  if (worst >= MIN_RUN)
    dups <- c(dups, sprintf("%s (run of %d)", nm, worst))
}
if (length(dups)) note("duplicated expressions: ", paste(dups, collapse = ", "))
cat("[5] no duplicated blocks      ",
    if (length(dups)) paste(length(dups), "script(s) affected") else "clean", "\n")


# -- 6. shared constants defined once -----------------------------------------
SHARED <- c("subtypes", "EXPECT", "cohort_order", "DECAY_PARAM",
            "cms_cols", "theme_fig", "save_figure")
redefined <- character()
for (nm in names(parsed)) {
  if (grepl("^R/00_|^R/utils/", nm)) next
  for (e in parsed[[nm]]) {
    if (is.call(e) && length(e) >= 3 &&
        as.character(e[[1]]) %in% c("<-", "=") && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% SHARED) {
      redefined <- c(redefined, sprintf("%s: %s", nm, as.character(e[[2]])))
    }
  }
}
if (length(redefined))
  note("shared constant redefined outside config: ",
       paste(unique(redefined), collapse = ", "))
cat("[6] shared constants          ",
    if (length(redefined)) paste(length(unique(redefined)), "redefinition(s)")
    else "defined once", "\n")


# -- verdict -------------------------------------------------------------------
cat("\n", strrep("=", 78), "\n", sep = "")
if (length(failures)) {
  cat("FAILED\n\n")
  for (f in failures) cat("  - ", f, "\n", sep = "")
  cat("\n")
  stop(length(failures), " repository check(s) failed.", call. = FALSE)
}
cat("All checks passed.\n")
cat(strrep("=", 78), "\n")
