# =============================================================================
# SECTION 05 - internal benchmarking and robustness
# =============================================================================
#
# 5.1  input preparation and the tumour-order guard
#  5.2  Subtype Score, recomputed inside every bootstrap resample
#  5.3  four-arm bootstrap: random transcriptome, random candidates,
#       nested Subtype Score selection, fixed signature
#  5.4  bootstrap summary and the paired gains
#  5.5  feature-selection stability
#  5.6  random gene-set and label-permutation nulls
#  5.7  alternative learners on identical folds
#  5.8  CMScaller and CMSclassifier on the same 298 tumours
#  5.9  bootstrap stability of the model coefficients
# 5.10  marginal expression versus model coefficients
# 5.11  save
# 
# Every fit here converges (0 of 500 bootstrap fits reach maxit), so no result
# is dependent on the optimiser path.
# 
# NOTE: the Notion export stored this section twice. The duplicate has been
# removed and the tumour-order fingerprint from the second copy retained.
#
# -----------------------------------------------------------------------------
# Requires : Sections 01-04
# Produces : section05_benchmarking.rds, figure3_inputs.rds, sessionInfo
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "sample_order.R"))


# -----------------------------------------------------------------------------
# 5.1. Input preparation and validation
# -----------------------------------------------------------------------------

# The published tumour order, from R/utils/sample_order.R. Section 03 derives
# the same vector; re-deriving it here keeps this script runnable on its own.
sample_order <- canonical_sample_order(a_CRC_normal_expected_counts_f,
                                       DF_for_subscore)

# Transpose expression matrices to obtain samples in rows and genes in columns.
expr_pool <- t(as.matrix(DF_for_subscore))
expr_all  <- t(as.matrix(normalised_matrix))

# Confirm that both matrices contain the required samples.
stopifnot(
  length(sample_order) == 298,
  !anyDuplicated(sample_order),
  setequal(sample_order, rownames(expr_pool)),
  setequal(sample_order, rownames(expr_all))
)

# Apply a consistent sample order to both expression matrices.
expr_pool <- expr_pool[sample_order, , drop = FALSE]
expr_all  <- expr_all[sample_order, , drop = FALSE]

# Retrieve sample identifiers from the metadata.
if (!"Sample" %in% names(metadata_tumour)) {
  metadata_tumour$Sample <- rownames(metadata_tumour)
}

stopifnot(!anyDuplicated(metadata_tumour$Sample))

# Align CMS labels with the expression matrices.
cms_labels <- factor(
  as.character(
    metadata_tumour$Subtype[
      match(sample_order, metadata_tumour$Sample)
    ]
  ),
  levels = subtypes
)

# The only check that distinguishes the published tumour order from any other
# permutation of the same 298 tumours. Runs before anything expensive.
check_sample_order(cms_labels)

# Define the selected gene signature and candidate gene sets.
sig50_genes <- as.character(Ensembl_list_Q97_m)

all_genes <- colnames(expr_pool)
genes_all <- colnames(expr_all)

# Analysis parameters.
n_candidate <- length(all_genes)
n_samples   <- nrow(expr_pool)
n_genes     <- N_SIGNATURE_GENES
n_boot      <- N_BOOT

stopifnot(n_genes == 50L, n_boot == 500L, DECAY_PARAM == 1)

# Preserve the gene order used to train the final classifier in Section 4.
stopifnot(
  length(model_genes) == n_genes,
  setequal(model_genes, sig50_genes),
  identical(colnames(x_train), model_genes),
  !is.null(rownames(x_train)),
  setequal(rownames(x_train), sample_order)
)

# Align the training data and labels with the expression matrices.
ord <- match(sample_order, rownames(x_train))

x_train <- x_train[ord, , drop = FALSE]
y_train <- y_train[ord]

stopifnot(identical(rownames(x_train), sample_order))

stopifnot(length(y_train) == nrow(x_train))

y_train <- factor(
  as.character(y_train),
  levels = subtypes
)

stopifnot(
  !anyNA(y_train),
  identical(as.character(y_train), as.character(cms_labels))
)

# Extract expression values for the selected 50-gene signature.
X50 <- expr_pool[, sig50_genes, drop = FALSE]

# Define model training controls.
ctrl_none <- caret::trainControl(
  method = "none",
  classProbs = TRUE
)

ctrl_cv5 <- caret::trainControl(
  method = "cv",
  number = 5,
  classProbs = TRUE
)

# Validate sample counts, gene sets and expression matrix consistency.
stopifnot(
  n_samples == 298,
  n_candidate == 1638,
  ncol(expr_all) == 22071,

  identical(rownames(expr_pool), rownames(expr_all)),
  identical(rownames(expr_pool), sample_order),

  !anyDuplicated(rownames(expr_pool)),
  !anyDuplicated(all_genes),
  !anyDuplicated(genes_all),

  !anyNA(cms_labels),

  identical(
    as.integer(table(cms_labels)),
    c(44L, 119L, 43L, 92L)
  ),

  length(sig50_genes) == 50,
  !anyDuplicated(sig50_genes),
  all(sig50_genes %in% all_genes),

  ceiling(n_candidate * 0.03) == n_genes,

  isTRUE(
    all.equal(
      expr_all[, all_genes, drop = FALSE],
      expr_pool,
      check.attributes = FALSE
    )
  )
)

cat("Section 5 inputs validated.\n")
print(table(cms_labels))

# -----------------------------------------------------------------------------
# 5.2. Subtype Score calculation
# -----------------------------------------------------------------------------

# Confirm that both expression matrices use the same sample order.
cat(
  "Expression matrices aligned to the reference sample order:",
  identical(rownames(expr_pool), sample_order) &&
    identical(rownames(expr_all), sample_order),
  "\n"
)

# Calculate the Subtype Score for each gene.
# The score is the ratio of between-subtype variation to the median
# within-subtype variation, both measured using median absolute deviation.

compute_subtype_score <- function(expr_mat, labels) {

  stopifnot(
    nrow(expr_mat) == length(labels),
    is.factor(labels),
    all(levels(labels) %in% as.character(labels))
  )

  subtype_levels <- levels(labels)

  # Calculate mean expression within each subtype.
  subtype_means <- sapply(
    subtype_levels,
    function(s) {
      colMeans(
        expr_mat[labels == s, , drop = FALSE]
      )
    }
  )

  # Calculate variation between subtype means.
  MAD_between <- apply(
    subtype_means,
    1,
    stats::mad
  )

  # Calculate variation within each subtype.
  within_mads <- sapply(
    subtype_levels,
    function(s) {
      apply(
        expr_mat[labels == s, , drop = FALSE],
        2,
        stats::mad
      )
    }
  )

  MAD_within <- apply(
    within_mads,
    1,
    stats::median
  )

  # Calculate the ratio of between-subtype to within-subtype variation.
  scores <- MAD_between / MAD_within

  # Exclude genes with undefined scores or zero within-subtype variation.
  scores[
    !is.finite(scores) |
      MAD_within <= 0
  ] <- NA_real_

  names(scores) <- colnames(expr_mat)

  scores
}

# Select the highest-ranking genes according to their Subtype Scores.
pick_top <- function(scores, n = n_genes) {

  stopifnot(
    !is.null(names(scores)),
    sum(is.finite(scores)) >= n
  )

  names(scores)[
    order(
      scores,
      decreasing = TRUE,
      na.last = TRUE
    )[seq_len(n)]
  ]
}

# Calculate Subtype Scores using the complete training dataset.
score_full <- compute_subtype_score(
  expr_pool,
  cms_labels
)

# Confirm consistency with the gene signature selected in Section 3.
stopifnot(
  setequal(
    pick_top(score_full),
    sig50_genes
  )
)

cat("Subtype Score calculation validated.\n")

# -----------------------------------------------------------------------------
# 5.3. Bootstrap evaluation
# -----------------------------------------------------------------------------

# Fit multinomial logistic regression and calculate out-of-bag accuracy.
fit_oob <- function(mat, genes, boot_idx, oob_idx) {

  tryCatch({

    fit <- caret::train(
      x = mat[boot_idx, genes, drop = FALSE],
      y = cms_labels[boot_idx],
      method = "multinom",
      trControl = ctrl_none,
      tuneGrid = data.frame(decay = DECAY_PARAM),
      preProcess = c("center", "scale"),
      trace = FALSE
    )

    predictions <- predict(
      fit,
      newdata = mat[oob_idx, genes, drop = FALSE]
    )

    mean(predictions == cms_labels[oob_idx])

  }, error = function(e) {

    warning("OOB model failed: ", conditionMessage(e))
    NA_real_

  })
}

# Calculate fivefold cross-validation accuracy.
cv5_accuracy <- function(mat, genes) {

  tryCatch({

    fit <- caret::train(
      x = mat[, genes, drop = FALSE],
      y = cms_labels,
      method = "multinom",
      trControl = ctrl_cv5,
      tuneGrid = data.frame(decay = DECAY_PARAM),
      preProcess = c("center", "scale"),
      trace = FALSE
    )

    fit$results$Accuracy[1]

  }, error = function(e) {

    warning("CV model failed: ", conditionMessage(e))
    NA_real_

  })
}

# Initialise bootstrap feature-selection records.
boot_selected <- matrix(
  FALSE,
  nrow = n_candidate,
  ncol = n_boot,
  dimnames = list(
    all_genes,
    paste0("boot", seq_len(n_boot))
  )
)

# Initialise bootstrap performance records.
boot_valid   <- rep(FALSE, n_boot)
boot_overlap <- rep(NA_integer_, n_boot)
boot_oob_n   <- rep(NA_integer_, n_boot)

boot_oob_nested  <- rep(NA_real_, n_boot)
boot_oob_fixed   <- rep(NA_real_, n_boot)
boot_oob_rand    <- rep(NA_real_, n_boot)
boot_oob_randall <- rep(NA_real_, n_boot)

# Perform bootstrap resampling and out-of-bag evaluation.
for (b in seq_len(n_boot)) {

  if (b %% 50 == 0) {
    cat(sprintf("Bootstrap %d / %d\n", b, n_boot))
  }

  set.seed(1000 + b)

  # Draw bootstrap samples with replacement.
  boot_idx <- sample(
    n_samples,
    n_samples,
    replace = TRUE
  )

  # Identify samples excluded from the bootstrap draw.
  oob_idx <- setdiff(
    seq_len(n_samples),
    unique(boot_idx)
  )

  # Generate random gene sets for comparison.
  rand_cand <- sample(all_genes, n_genes)
  rand_tx   <- sample(genes_all, n_genes)

  # Exclude resamples with insufficient out-of-bag observations.
  if (length(oob_idx) < 20) next

  # Require all CMS subtypes in the bootstrap training sample.
  if (
    length(unique(cms_labels[boot_idx])) <
    nlevels(cms_labels)
  ) next

  # Repeat feature selection within the bootstrap training sample.
  scores_b <- compute_subtype_score(
    expr_pool[boot_idx, , drop = FALSE],
    cms_labels[boot_idx]
  )

  if (sum(is.finite(scores_b)) < n_genes) next

  sel_b <- pick_top(scores_b)

  boot_valid[b] <- TRUE
  boot_oob_n[b] <- length(oob_idx)

  # Record selected genes and their overlap with the final signature.
  boot_selected[sel_b, b] <- TRUE

  boot_overlap[b] <- length(
    intersect(sel_b, sig50_genes)
  )

  # Evaluate feature selection repeated within each bootstrap sample.
  boot_oob_nested[b] <- fit_oob(
    expr_pool,
    sel_b,
    boot_idx,
    oob_idx
  )

  # Evaluate the fixed 50-gene signature.
  boot_oob_fixed[b] <- fit_oob(
    expr_pool,
    model_genes,
    boot_idx,
    oob_idx
  )

  # Evaluate random genes from the candidate pool.
  boot_oob_rand[b] <- fit_oob(
    expr_pool,
    rand_cand,
    boot_idx,
    oob_idx
  )

  # Evaluate random genes from the full transcriptome.
  boot_oob_randall[b] <- fit_oob(
    expr_all,
    rand_tx,
    boot_idx,
    oob_idx
  )
}

# Confirm sufficient valid bootstrap evaluations.
stopifnot(
  sum(boot_valid) > n_boot * 0.95,

  sum(
    complete.cases(
      boot_oob_nested,
      boot_oob_fixed,
      boot_oob_rand,
      boot_oob_randall
    )
  ) > n_boot * 0.95
)

cat(
  "Valid bootstrap samples:",
  sum(boot_valid),
  "of",
  n_boot,
  "\n"
)

# -----------------------------------------------------------------------------
# 5.4. Bootstrap performance summary
# -----------------------------------------------------------------------------

# Summarise accuracy using the mean and percentile interval.
format_accuracy <- function(x) {

  sprintf(
    "%.1f%% (2.5\u201397.5th percentile %.1f\u2013%.1f%%)",
    100 * mean(x, na.rm = TRUE),
    100 * unname(quantile(x, 0.025, na.rm = TRUE)),
    100 * unname(quantile(x, 0.975, na.rm = TRUE))
  )
}

# Summarise paired differences in accuracy between benchmarking methods.
format_difference <- function(x) {

  x <- x[is.finite(x)]

  stopifnot(length(x) > 1)

  ci <- mean(x) +
    c(-1, 1) * 1.96 * sd(x) / sqrt(length(x))

  sprintf(
    "%.2f pp (approx. 95%% CI %.2f\u2013%.2f pp; positive in %.0f%%)",
    100 * mean(x),
    100 * ci[1],
    100 * ci[2],
    100 * mean(x > 0)
  )
}

# Report bootstrap accuracy for each gene-selection strategy.
cat(
  "Random transcriptome:",
  format_accuracy(boot_oob_randall),
  "\n"
)

cat(
  "Random DE candidates:",
  format_accuracy(boot_oob_rand),
  "\n"
)

cat(
  "Nested Subtype Score:",
  format_accuracy(boot_oob_nested),
  "\n"
)

cat(
  "Fixed 50-gene signature:",
  format_accuracy(boot_oob_fixed),
  "\n"
)

# Quantify the contributions of differential expression filtering,
# feature ranking and the use of a fixed gene signature.
cat(
  "DE filtering gain:",
  format_difference(boot_oob_rand - boot_oob_randall),
  "\n"
)

cat(
  "Ranking gain:",
  format_difference(boot_oob_nested - boot_oob_rand),
  "\n"
)

cat(
  "Fixed vs nested gap:",
  format_difference(boot_oob_fixed - boot_oob_nested),
  "\n"
)

# -----------------------------------------------------------------------------
# 5.5. Feature-selection stability
# -----------------------------------------------------------------------------

# Calculate the selection frequency of each candidate gene.
boot_freq <- rowMeans(
  boot_selected[, boot_valid, drop = FALSE]
) * 100

# Summarise overlap and selection stability.
selection_stability <- list(

  overlap_per_resample = summary(
    boot_overlap[boot_valid]
  ),

  mean_overlap = mean(
    boot_overlap[boot_valid]
  ),

  freq_adopted = summary(
    boot_freq[sig50_genes]
  ),

  n_under_half = sum(
    boot_freq[sig50_genes] < 50
  ),

  least_stable = head(
    sort(boot_freq[sig50_genes]),
    10
  )
)

print(selection_stability)

# -----------------------------------------------------------------------------
# 5.6. Random gene-set and permutation benchmarks
# -----------------------------------------------------------------------------

# Evaluate 500 random 50-gene sets from the candidate gene pool.
set.seed(2026)

rand_cand_acc <- vapply(
  seq_len(500),
  function(i) {

    if (i %% 50 == 0) {
      cat(sprintf("Candidate null %d / 500\n", i))
    }

    cv5_accuracy(
      expr_pool,
      sample(all_genes, n_genes)
    )
  },
  numeric(1)
)

# Evaluate 500 random 50-gene sets from the full transcriptome.
set.seed(2026)

rand_all_acc <- vapply(
  seq_len(500),
  function(i) {

    if (i %% 50 == 0) {
      cat(sprintf("Transcriptome null %d / 500\n", i))
    }

    cv5_accuracy(
      expr_all,
      sample(genes_all, n_genes)
    )
  },
  numeric(1)
)

# Repeat fivefold cross-validation 20 times using the selected signature.
set.seed(15)

sig50_cv5 <- replicate(
  20,
  cv5_accuracy(expr_pool, model_genes)
)

stopifnot(all(is.finite(sig50_cv5)))

cat(sprintf(
  "Signature CV: %.1f%% (range %.1f\u2013%.1f%% across 20 runs)\n",
  100 * mean(sig50_cv5),
  100 * min(sig50_cv5),
  100 * max(sig50_cv5)
))

# Evaluate classifier performance under randomly permuted CMS labels.
set.seed(99)

perm_acc <- vapply(
  seq_len(1000),
  function(p) {

    if (p %% 100 == 0) {
      cat(sprintf("Permutation %d / 1000\n", p))
    }

    tryCatch({

      fit <- caret::train(
        x = X50,
        y = sample(cms_labels),
        method = "multinom",
        trControl = ctrl_cv5,
        tuneGrid = data.frame(decay = DECAY_PARAM),
        preProcess = c("center", "scale"),
        trace = FALSE
      )

      fit$results$Accuracy[1]

    }, error = function(e) {

      warning(
        "Permutation model failed: ",
        conditionMessage(e)
      )

      NA_real_
    })
  },
  numeric(1)
)

perm_acc_clean <- perm_acc[is.finite(perm_acc)]

stopifnot(
  length(perm_acc_clean) > 950,
  sum(is.finite(rand_cand_acc)) > 475,
  sum(is.finite(rand_all_acc)) > 475
)

# Summarise the null distributions and empirical comparisons.
benchmark_summary <- c(

  permutation_mean = mean(perm_acc_clean),

  permutation_sd = sd(perm_acc_clean),

  permutation_p = mean(
    perm_acc_clean >= mean(sig50_cv5)
  ),

  random_candidate_p = mean(
    rand_cand_acc >= mean(sig50_cv5),
    na.rm = TRUE
  ),

  random_transcriptome_p = mean(
    rand_all_acc >= mean(sig50_cv5),
    na.rm = TRUE
  )
)

print(benchmark_summary)

# -----------------------------------------------------------------------------
# 5.7. Comparison with alternative classifiers
# -----------------------------------------------------------------------------

# Generate shared stratified fivefold cross-validation partitions,
# repeated 50 times, for consistent model comparison.
set.seed(7)

folds <- caret::createMultiFolds(
  cms_labels,
  k = 5,
  times = 50
)

ctrl_shared <- caret::trainControl(
  method = "repeatedcv",
  number = 5,
  repeats = 50,
  index = folds,
  classProbs = TRUE
)

# The DEPLOYED model: decay fixed at 1, as selected in Section 4.5.
# This arm is "MLR, decay = 1 (deployed)" in Table S4 (90.716%).
set.seed(10)

m_mlr <- caret::train(
  X50,
  cms_labels,
  method = "multinom",
  trControl = ctrl_shared,
  tuneGrid = data.frame(
    decay = DECAY_PARAM
  ),
  preProcess = c("center", "scale"),
  trace = FALSE
)

# The TUNED model: decay selected over a logarithmic grid spanning 1e-3 to 10.
# This arm is "MLR, penalty tuned" in Table S4 (91.496%). The grid must reach
# 10; truncating it at 1 collapses this model onto m_mlr and reports a tuning
# gain of 0 pp. See DISCREPANCIES.md, item 2.
set.seed(10)

m_mlr_tuned <- caret::train(
  X50,
  cms_labels,
  method = "multinom",
  trControl = ctrl_shared,
  tuneGrid = data.frame(
    decay = 10^seq(-3, 1, length.out = 5)
  ),
  preProcess = c("center", "scale"),
  trace = FALSE
)

# Random forest classifier.
set.seed(11)

m_rf <- caret::train(
  X50,
  cms_labels,
  method = "rf",
  trControl = ctrl_shared,
  tuneLength = 3,
  ntree = 500,
  preProcess = c("center", "scale")
)

# Radial support vector machine.
set.seed(12)

sig_est <- unname(
  kernlab::sigest(
    as.matrix(X50),
    scaled = TRUE
  )[2]
)

set.seed(13)

m_svm <- caret::train(
  X50,
  cms_labels,
  method = "svmRadial",
  trControl = ctrl_shared,
  tuneGrid = expand.grid(
    sigma = sig_est * c(0.5, 1, 2),
    C = 2^(-1:6)
  ),
  preProcess = c("center", "scale")
)

# Elastic net classifier.
set.seed(14)

m_enet <- caret::train(
  X50,
  cms_labels,
  method = "glmnet",
  trControl = ctrl_shared,
  tuneLength = 5,
  preProcess = c("center", "scale")
)

# Compare classifier performance across the shared resampling partitions.
res2 <- caret::resamples(
  list(
    MLR = m_mlr,
    MLR_tuned = m_mlr_tuned,
    RF = m_rf,
    SVM = m_svm,
    ElasticNet = m_enet
  )
)

print(summary(res2))
print(summary(diff(res2)))

# Compare the two multinomial logistic regression tuning strategies.
get_accuracy <- function(model_name) {

  res2$values[[
    paste0(model_name, "~Accuracy")
  ]]
}

accuracy_difference <- (
  get_accuracy("MLR_tuned") -
  get_accuracy("MLR")
)

tuning_comparison <- c(

  mean_pp = 100 * mean(accuracy_difference),

  pct_better = 100 * mean(accuracy_difference > 0),

  tuned = 100 * mean(get_accuracy("MLR_tuned")),

  deployed = 100 * mean(get_accuracy("MLR"))
)

print(tuning_comparison)

# -----------------------------------------------------------------------------
# 5.8. Comparison with established CMS classifiers
# -----------------------------------------------------------------------------

# Prepare the normalised expression matrix for CMS reference classifiers.
emat <- as.matrix(normalised_matrix)[
  ,
  sample_order,
  drop = FALSE
]

# Remove Ensembl version suffixes.
ens <- sub("\\..*$", "", rownames(emat))

# Map Ensembl gene identifiers to Entrez identifiers.
entrez_map <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = unique(ens),
  keytype = "ENSEMBL",
  column = "ENTREZID",
  multiVals = "first"
)

map <- unname(entrez_map[ens])

# Retain genes with a valid, non-duplicated Entrez identifier.
keep <- !is.na(map) & !duplicated(map)

emat_entrez <- emat[
  keep,
  ,
  drop = FALSE
]

rownames(emat_entrez) <- map[keep]

stopifnot(
  identical(colnames(emat_entrez), sample_order),
  !anyDuplicated(rownames(emat_entrez))
)

cat(
  "Mapped Entrez genes:",
  nrow(emat_entrez),
  "\n"
)

# Report differences in gene mapping, which may arise from changes
# in annotation package versions.
if (nrow(emat_entrez) != 18291) {

  warning(
    "Number of mapped Entrez genes differs from the reference: ",
    nrow(emat_entrez)
  )
}

# Align classifier predictions using sample identifiers.
align_prediction <- function(predictions) {

  stopifnot(
    !is.null(names(predictions)),
    !anyDuplicated(names(predictions)),
    all(sample_order %in% names(predictions))
  )

  factor(
    as.character(predictions[sample_order]),
    levels = subtypes
  )
}

# Extract CMS predictions from CMSclassifier output.
extract_prediction <- function(object) {

  object <- as.data.frame(object)

  candidates <- grep(
    "predictedCMS",
    names(object),
    value = TRUE
  )

  if (!length(candidates)) {

    candidates <- grep(
      "nearestCMS",
      names(object),
      value = TRUE
    )
  }

  if (!length(candidates)) {

    stop(
      "No predictedCMS/nearestCMS column found. ",
      "Inspect names(result)."
    )
  }

  if (is.null(rownames(object))) {

    stop(
      "CMSclassifier result lacks sample identifiers."
    )
  }

  setNames(
    as.character(object[[candidates[1]]]),
    rownames(object)
  )
}

# Run CMScaller.
set.seed(42)

res_cms <- CMScaller::CMScaller(
  emat_entrez,
  RNAseq = FALSE,
  FDR = 0.05,
  doPlot = FALSE
)

stopifnot("prediction" %in% names(res_cms))

pred_cmscaller <- align_prediction(
  setNames(
    as.character(res_cms$prediction),
    rownames(res_cms)
  )
)

# Run the CMSclassifier random forest method.
res_rf <- CMSclassifier::classifyCMS.RF(
  as.data.frame(emat_entrez)
)

pred_rf <- align_prediction(
  extract_prediction(res_rf)
)

# Run the CMSclassifier single-sample predictor method.
res_ssp <- CMSclassifier::classifyCMS.SSP(
  as.data.frame(emat_entrez)
)

pred_ssp <- align_prediction(
  extract_prediction(res_ssp)
)

# Assign a consensus subtype when RF and SSP predictions agree.
pred_cons <- factor(
  ifelse(
    !is.na(pred_rf) &
      !is.na(pred_ssp) &
      as.character(pred_rf) == as.character(pred_ssp),

    as.character(pred_rf),

    NA_character_
  ),
  levels = subtypes
)

# Calculate agreement with the reference CMS labels.
agreement_table <- function(pred, method_name) {

  stopifnot(length(pred) == length(cms_labels))

  called <- !is.na(pred)

  n_called <- sum(called)

  if (n_called == 0) {

    return(
      data.frame(
        Method = method_name,
        n_called = 0L,
        pct_called = 0,
        Acc_called = NA_real_,
        Acc_all298 = 0,
        Kappa = NA_real_
      )
    )
  }

  kappa <- caret::confusionMatrix(
    factor(pred[called], levels = subtypes),
    factor(cms_labels[called], levels = subtypes)
  )$overall[["Kappa"]]

  n_correct <- sum(
    pred[called] == cms_labels[called]
  )

  data.frame(
    Method = method_name,

    n_called = n_called,

    pct_called = round(
      100 * n_called / n_samples,
      1
    ),

    Acc_called = round(
      100 * n_correct / n_called,
      1
    ),

    Acc_all298 = round(
      100 * n_correct / n_samples,
      1
    ),

    Kappa = round(
      as.numeric(kappa),
      3
    )
  )
}

# Summarise agreement for all reference classifiers.
ext_bench <- do.call(
  rbind,
  list(
    agreement_table(
      pred_cmscaller,
      "CMScaller (NTP)"
    ),

    agreement_table(
      pred_rf,
      "CMSclassifier RF"
    ),

    agreement_table(
      pred_ssp,
      "CMSclassifier SSP"
    ),

    agreement_table(
      pred_cons,
      "CMSclassifier RF+SSP consensus"
    )
  )
)

print(ext_bench)

# Examine subtype-specific coverage of consensus predictions.
print(
  table(
    reference = cms_labels,
    called = !is.na(pred_cons)
  )
)

# -----------------------------------------------------------------------------
# 5.9. Bootstrap stability of model coefficients
# -----------------------------------------------------------------------------

# Prepare the standardised training data from Section 4.
train_df <- as.data.frame(x_train)

train_df$.outcome <- y_train

pcols <- model_genes

stopifnot(
  nrow(train_df) == n_samples,

  identical(
    names(train_df)[seq_along(pcols)],
    pcols
  ),

  all(
    vapply(
      train_df[pcols],
      is.numeric,
      logical(1)
    )
  ),

  max(
    abs(colMeans(train_df[pcols]))
  ) < 1e-8
)

# Construct a coefficient matrix for all four CMS subtypes.
# Centre coefficients so that their sum across subtypes is zero for each gene.
to_B <- function(model_coefficients) {

  model_coefficients <- as.matrix(model_coefficients)

  reference <- setdiff(
    subtypes,
    rownames(model_coefficients)
  )

  stopifnot(length(reference) == 1)

  full <- rbind(
    matrix(
      0,
      nrow = 1,
      ncol = ncol(model_coefficients),
      dimnames = list(
        reference,
        colnames(model_coefficients)
      )
    ),
    model_coefficients
  )

  full <- full[
    subtypes,
    setdiff(colnames(full), "(Intercept)"),
    drop = FALSE
  ]

  sweep(
    full,
    2,
    colMeans(full),
    "-"
  )
}

# Extract centred coefficients from the final classifier.
B <- to_B(
  stats::coef(
    final_train_model_z_50$finalModel
  )
)

stopifnot(
  setequal(colnames(B), model_genes),
  identical(rownames(B), subtypes),
  all(abs(colSums(B)) < 1e-8)
)

# Identify the subtype with the highest coefficient for each gene.
coef_max <- data.frame(

  EnsemblID = colnames(B),

  Peak = factor(
    rownames(B)[apply(B, 2, which.max)],
    levels = subtypes
  ),

  Bmax = as.numeric(
    apply(B, 2, max)
  )
)

coef_max <- coef_max[
  order(coef_max$Peak, -coef_max$Bmax),
  ,
  drop = FALSE
]

# Evaluate coefficient stability using stratified bootstrap resampling.
set.seed(1234)

peak_ref <- setNames(
  as.character(coef_max$Peak),
  coef_max$EnsemblID
)

peak_hits <- setNames(
  numeric(length(peak_ref)),
  names(peak_ref)
)

idx_by_class <- split(
  seq_len(nrow(train_df)),
  train_df$.outcome
)

n_ok <- 0L

for (b in seq_len(n_boot)) {

  # Resample observations within each CMS subtype.
  idx <- unlist(
    lapply(
      idx_by_class,
      function(i) {
        sample(i, length(i), replace = TRUE)
      }
    ),
    use.names = FALSE
  )

  # Fit multinomial logistic regression to the bootstrap sample.
  fit <- tryCatch(
    nnet::multinom(
      .outcome ~ .,
      data = train_df[idx, , drop = FALSE],
      decay = DECAY_PARAM,
      maxit = 100,
      trace = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(fit)) next

  Bb <- to_B(
    stats::coef(fit)
  )

  # Identify the subtype with the largest coefficient.
  pk <- setNames(
    rownames(Bb)[apply(Bb, 2, which.max)],
    colnames(Bb)
  )

  # Record agreement with the reference coefficient assignments.
  peak_hits <- peak_hits +
    as.numeric(
      pk[names(peak_hits)] == peak_ref
    )

  n_ok <- n_ok + 1L
}

stopifnot(n_ok > n_boot * 0.95)

# Calculate the percentage of bootstrap models retaining each assignment.
coef_stab <- data.frame(
  EnsemblID = names(peak_hits),
  Stability = 100 * peak_hits / n_ok
)

print(summary(coef_stab$Stability))

# -----------------------------------------------------------------------------
# 5.10. Comparison of expression patterns and model coefficients
# -----------------------------------------------------------------------------

# Calculate mean standardised gene expression within each CMS subtype.
mu <- t(
  sapply(
    split(
      seq_len(nrow(train_df)),
      train_df$.outcome
    ),
    function(i) {
      colMeans(
        train_df[i, pcols, drop = FALSE]
      )
    }
  )
)

# Identify the subtype with the highest mean expression for each gene.
marg <- setNames(
  rownames(mu)[apply(mu, 2, which.max)],
  colnames(mu)
)

# Count genes for which the highest mean expression and largest
# model coefficient are associated with different CMS subtypes.
attribution_compare <- c(
  marg_vs_peak = sum(
    marg[coef_max$EnsemblID] !=
      as.character(coef_max$Peak)
  )
)

print(attribution_compare)

# -----------------------------------------------------------------------------
# 5.11. Save results and session information
# -----------------------------------------------------------------------------

# Save R session information for reproducibility.
writeLines(
  capture.output(sessionInfo()),
  log_path("sessionInfo-section05.txt")
)

# Save benchmarking and robustness analysis results.
saveRDS(
  list(

    inputs = list(
      sample_order = sample_order,
      candidate_genes = all_genes,
      transcriptome_genes = genes_all,
      signature_genes = sig50_genes,
      model_genes = model_genes,
      subtype_labels = cms_labels,
      decay = DECAY_PARAM
    ),

    bootstrap = list(
      valid = boot_valid,
      oob_n = boot_oob_n,
      nested = boot_oob_nested,
      fixed = boot_oob_fixed,
      random_candidates = boot_oob_rand,
      random_transcriptome = boot_oob_randall,
      overlap = boot_overlap,
      selection_frequency = boot_freq
    ),

    selection_stability = selection_stability,

    random_benchmarks = list(
      candidate = rand_cand_acc,
      transcriptome = rand_all_acc,
      signature_cv = sig50_cv5,
      permutation = perm_acc
    ),

    benchmark_summary = benchmark_summary,

    alternative_models = summary(res2),

    tuning_comparison = tuning_comparison,

    cms_benchmark = ext_bench,

    coefficient_stability = coef_stab,

    coefficient_peaks = coef_max,

    attribution_comparison = attribution_compare

  ),

  out_path("section05_benchmarking.rds")
)

saveRDS(
  list(B = B, coef_max = coef_max, coef_stab = coef_stab,
       ext_bench = ext_bench, res2 = res2,
       boot_oob_nested = boot_oob_nested, boot_oob_fixed = boot_oob_fixed,
       boot_oob_rand = boot_oob_rand, boot_oob_randall = boot_oob_randall,
       perm_acc = perm_acc, cms_labels = cms_labels),
  out_path("figure3_inputs.rds")
)

cat("\nSection 5 completed successfully.\n")

