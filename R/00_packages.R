# =============================================================================
# 00_packages.R - every package the pipeline needs, declared in one place
# =============================================================================
#
# Sourced by every analysis and figure script, so each script runs standalone
# in a fresh session rather than inheriting attachments from earlier sections.
# Sourcing it twice is harmless.
#
# Packages called only through name::fun() are checked but not attached.
# =============================================================================

if (!isTRUE(getOption("crc.packages.loaded"))) {

  # --- attached: needed for infix operators, formulas or bare function calls
  .crc_attach <- c(
    # data manipulation
    "dplyr", "tidyr", "tibble", "reshape2",
    # expression and differential expression
    "limma", "edgeR", "DESeq2", "GEOquery", "Biobase",
    # annotation
    "biomaRt", "org.Hs.eg.db", "AnnotationDbi", "hgu133plus2.db",
    # machine learning
    "caret", "nnet", "randomForest", "kernlab", "glmnet", "pROC",
    # CMS reference classifiers
    "CMSclassifier", "CMScaller",
    # networks, enrichment, survival
    "WGCNA", "clusterProfiler", "survival", "DescTools",
    # figures
    "ggplot2", "patchwork", "grid"
  )

  # --- namespace only: always called as pkg::fun()
  .crc_namespace <- c(
    "vroom", "readxl", "matrixStats", "scales", "ggrepel",
    "ComplexHeatmap", "circlize", "utils", "stats", "methods"
  )

  .crc_missing <- c(.crc_attach, .crc_namespace)[
    !vapply(c(.crc_attach, .crc_namespace), requireNamespace,
            logical(1), quietly = TRUE)
  ]

  if (length(.crc_missing)) {
    stop("Install the following packages before running the pipeline:\n  ",
         paste(.crc_missing, collapse = ", "),
         "\nSee README.md, section 'Installation'.", call. = FALSE)
  }

  for (.p in .crc_attach) {
    suppressPackageStartupMessages(
      library(.p, character.only = TRUE, quietly = TRUE)
    )
  }

  # WGCNA masks stats::cor with its own implementation, and dplyr masks
  # stats::filter and stats::lag. Pin the ones the analysis depends on so
  # behaviour cannot change with library load order.
  cor_    <- WGCNA::cor
  filter_ <- dplyr::filter
  select_ <- dplyr::select

  rm(.p, .crc_attach, .crc_namespace, .crc_missing)

  options(crc.packages.loaded = TRUE)
}
