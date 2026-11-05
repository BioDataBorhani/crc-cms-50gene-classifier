# =============================================================================
# 00_config.R - project paths, output locations and shared constants
# =============================================================================
#
# Sourced by every analysis and figure script. Sourcing it twice is harmless.
#
# The project root is resolved in this order:
#   1. options(crc.root = "/path/to/repo")
#   2. the CRC_ROOT environment variable
#   3. the current working directory
#
# Nothing in this repository calls setwd(), and no path is hard-coded to a
# particular machine.
# =============================================================================

if (!isTRUE(getOption("crc.config.loaded"))) {

  .crc_find_root <- function() {
    opt <- getOption("crc.root", NULL)
    if (!is.null(opt) && dir.exists(opt)) return(normalizePath(opt, mustWork = TRUE))

    env <- Sys.getenv("CRC_ROOT", unset = NA_character_)
    if (!is.na(env) && dir.exists(env)) return(normalizePath(env, mustWork = TRUE))

    normalizePath(getwd(), mustWork = TRUE)
  }

  PROJECT_ROOT <- .crc_find_root()

  # --- input and output locations ------------------------------------------
  DATA_DIR   <- file.path(PROJECT_ROOT, "Data")
  OUT_DIR    <- file.path(PROJECT_ROOT, "out")
  TABLE_DIR  <- file.path(OUT_DIR, "tables")
  FIGURE_DIR <- file.path(OUT_DIR, "figures")
  MODEL_DIR  <- file.path(OUT_DIR, "models")
  LOG_DIR    <- file.path(OUT_DIR, "logs")
  CACHE_DIR  <- file.path(OUT_DIR, "cache")

  for (.d in c(OUT_DIR, TABLE_DIR, FIGURE_DIR, MODEL_DIR, LOG_DIR, CACHE_DIR)) {
    dir.create(.d, recursive = TRUE, showWarnings = FALSE)
  }
  rm(.d)

  # --- path helpers ---------------------------------------------------------
  # Used on BOTH sides of every save/load pair, so a rename can never break
  # one side only. tools/check_repository.R verifies the resulting graph.
  data_path   <- function(...) file.path(DATA_DIR, ...)
  out_path    <- function(...) file.path(OUT_DIR, ...)
  table_path  <- function(...) file.path(TABLE_DIR, ...)
  figure_path <- function(...) file.path(FIGURE_DIR, ...)
  model_path  <- function(...) file.path(MODEL_DIR, ...)
  log_path    <- function(...) file.path(LOG_DIR, ...)
  cache_path  <- function(...) file.path(CACHE_DIR, ...)

  # --- shared constants -----------------------------------------------------
  # Defined once. Scripts must not redefine these.
  subtypes <- c("CMS1", "CMS2", "CMS3", "CMS4")

  # Six external validation cohorts and their expected tumour counts.
  # sum(EXPECT) == 1377 profiled; 1043 of these carry a reference CMS label.
  EXPECT <- c(GSE39582 = 585L, KAP230608 = 212L, GSE14333 = 290L,
              GSE37892 = 130L, CPTAC = 106L, GSE86562 = 54L)
  cohort_order <- names(EXPECT)

  # Adopted signature threshold. The 50 genes are the top ceiling(1638 * 0.03).
  PRIMARY_THRESHOLD <- "Q97"
  N_SIGNATURE_GENES <- 50L
  N_CANDIDATE_GENES <- 1638L
  N_TUMOURS         <- 298L

  # Deployed model hyperparameter, selected in Section 4.5 by Cohen's kappa.
  DECAY_PARAM <- 1

  # Resampling sizes used throughout. Changing these changes published numbers.
  N_BOOT      <- 500L
  N_PERM      <- 1000L
  N_NULL_SETS <- 500L
  N_CV_REPEAT <- 50L

  # Sample order guard. The bootstrap in Section 5 and the cross-validation
  # folds in Sections 4-5 resample by POSITION, so the row order of the
  # expression matrix is part of the analysis specification. This fingerprint
  # is the first 16 CMS labels as integers in the published sample order.
  # See DISCREPANCIES.md, item 1.
  SAMPLE_ORDER_FINGERPRINT <- "4332232234224421"

  stopifnot(sum(EXPECT) == 1377L, length(subtypes) == 4L)

  options(crc.config.loaded = TRUE)
  message("Project root: ", PROJECT_ROOT)
}
