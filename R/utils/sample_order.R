# =============================================================================
# R/utils/sample_order.R - the canonical tumour order, and its guard
# =============================================================================
#
# WHY THIS FILE EXISTS
#
# The bootstrap in Section 5.3, the within-class bootstrap in Section 5.9 and
# caret's cross-validation folds all resample by POSITION:
#
#     boot_idx <- sample(n_samples, n_samples, replace = TRUE)
#
# draws row indices, not sample identifiers. The row order of the expression
# matrix is therefore part of the analysis specification, not an incidental
# storage detail. Two matrices holding identical values in a different column
# order produce different resamples and different published figures.
#
# The published order is the column order of the filtered count matrix
# restricted to the 298 analysed tumours - that is, the order in which samples
# entered voom(). It is derived here, in one place, and used by every section
# that needs it, so the two call sites cannot drift apart.
#
# See DISCREPANCIES.md, item 1.
# =============================================================================

#' The published tumour order.
#'
#' @param count_matrix the filtered count matrix from Section 1.5
#'   (a_CRC_normal_expected_counts_f), whose column order defines the order.
#' @param analysis_matrix the candidate expression matrix from Section 3.2
#'   (DF_for_subscore), whose column names define membership.
#' @return a character vector of 298 sample identifiers.
canonical_sample_order <- function(count_matrix, analysis_matrix) {
  order_source <- colnames(count_matrix)
  members      <- colnames(analysis_matrix)

  stopifnot(!is.null(order_source), !is.null(members),
            !anyDuplicated(order_source), !anyDuplicated(members),
            all(members %in% order_source))

  so <- intersect(order_source, members)

  stopifnot(length(so) == N_TUMOURS, setequal(so, members))
  so
}

#' Fail loudly if the tumour order is not the published one.
#'
#' Every other assertion in Section 5 passes on a wrong order - checking
#' `identical(rownames(expr_pool), sample_order)` is trivially true when
#' `sample_order` is itself wrong. This fingerprint is the only check that
#' distinguishes the published order from any other permutation of the same
#' 298 tumours, so it runs before anything expensive.
#'
#' @param cms_labels the subtype factor, in the order being used.
#' @param expected the 16-character fingerprint; defaults to the published one.
check_sample_order <- function(cms_labels, expected = SAMPLE_ORDER_FINGERPRINT) {
  stopifnot(is.factor(cms_labels), nlevels(cms_labels) == 4L)

  observed <- paste(head(as.integer(cms_labels), 16L), collapse = "")

  if (!identical(observed, expected)) {
    stop("Tumour order does not match the published analysis.\n",
         "  expected fingerprint: ", expected, "\n",
         "  observed fingerprint: ", observed, "\n",
         "Every resampling figure in Sections 4, 5 and 9 depends on this ",
         "order.\nSee R/utils/sample_order.R and DISCREPANCIES.md item 1.",
         call. = FALSE)
  }

  message("Tumour order verified (fingerprint ", observed, ").")
  invisible(TRUE)
}
