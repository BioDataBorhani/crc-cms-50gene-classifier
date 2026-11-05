# =============================================================================
# SECTION 04 - multinomial logistic regression and model evaluation
# =============================================================================
#
# final_model_50         decay tuned by Cohen's kappa over repeated 5-fold CV
# final_model_result_50  internal performance, 1,000 iterations of stratified
#                        5-fold CV, for each of the ten thresholds
# final_train_model_z_50 the deployed model: all 298 tumours, decay = 1,
#                        externally z-scored expression
# 
# The deployed model is trained on z-scored input, which is what makes the
# within-cohort z-scoring in predict_cohort() the matching operation at
# prediction time.
#
# -----------------------------------------------------------------------------
# Requires : Sections 02, 03
# Produces : final_model_50, final_model_result_50, final_train_model_z_50,
#            model_genes, x_train, y_train, comparison_table, df_importance_50,
#            sym_map, coef_centred
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))

# Section 4.1: Model training strategy

# final_model_50: Hyperparameter tuning using repeated 5-fold CV
#                 (10 repeats), selecting decay by Cohen's kappa.
# final_model_result_50: Internal performance evaluation using
#                        1,000 iterations of stratified 5-fold CV.
# final_train_model_z_50: Final model trained on all 298 tumours
#                         using decay = 1 and z-scored expression.
#                         Used for external validation.

# Section 4.2
mn_model <- function(EnsemblIDs, Expr_mat, metadata_tumour,
                     seed = 42, n_iterations = 1000, n_folds = 5,
                     verbose = TRUE) {

  expr_tmp <- Expr_mat[EnsemblIDs[EnsemblIDs %in% rownames(Expr_mat)], , drop = FALSE]
  n_genes  <- nrow(expr_tmp)
  if (n_genes == 0) stop("No matching genes found in expression matrix")

  df <- data.frame(t(expr_tmp))
  df$Subtype <- factor(metadata_tumour$Subtype[
    match(rownames(df), metadata_tumour$Sample)],
    levels = c("CMS1", "CMS2", "CMS3", "CMS4"))
  df <- df[!is.na(df$Subtype), , drop = FALSE]

  subtypes  <- levels(df$Subtype)
  n_samples <- nrow(df)

  acc_vec <- kappa_vec <- auc_vec <- numeric(n_iterations)
  mk <- function() matrix(NA, n_iterations, length(subtypes),
                          dimnames = list(NULL, subtypes))
  sens_mat <- spec_mat <- ppv_mat <- npv_mat <- auc_mat <- mk()
  all_preds_list <- vector("list", n_iterations)
  last_model <- NULL

  for (i in seq_len(n_iterations)) {
    set.seed(seed + i)
    ctrl <- trainControl(method = "cv", number = n_folds,
                         classProbs = TRUE, savePredictions = "final")

    model <- withCallingHandlers(
      train(Subtype ~ ., data = df, method = "multinom", trControl = ctrl,
            tuneGrid = data.frame(decay = 1), trace = FALSE,
            preProcess = c("center", "scale"), metric = "Kappa"),
      warning = function(w) {
        if (grepl("missing values in resampled performance", conditionMessage(w)))
          invokeRestart("muffleWarning")
      })

    preds <- model$pred %>% filter(decay == model$bestTune$decay)
    all_preds_list[[i]] <- preds %>% dplyr::mutate(iteration = i)

    cm <- confusionMatrix(preds$pred, preds$obs)
    acc_vec[i]   <- cm$overall["Accuracy"]
    kappa_vec[i] <- cm$overall["Kappa"]
    sens_mat[i, ] <- cm$byClass[, "Sensitivity"]
    spec_mat[i, ] <- cm$byClass[, "Specificity"]
    ppv_mat[i, ]  <- cm$byClass[, "Pos Pred Value"]
    npv_mat[i, ]  <- cm$byClass[, "Neg Pred Value"]

    auc_vals <- sapply(subtypes, function(cls) {
      tryCatch({
        if (!cls %in% names(preds)) return(NA_real_)
        binary_obs <- as.integer(preds$obs == cls)
        if (length(unique(binary_obs)) < 2) return(NA_real_)
        as.numeric(pROC::auc(pROC::roc(binary_obs, preds[[cls]],
                                       levels = c(0, 1), direction = "<",
                                       quiet = TRUE)))
      }, error = function(e) NA_real_)
    })
    auc_mat[i, ] <- auc_vals
    auc_vec[i]   <- mean(auc_vals, na.rm = TRUE)

    if (i == n_iterations) last_model <- model
    if (verbose && i %% 100 == 0)
      cat(sprintf("  %4d/%d | Acc=%.4f | K=%.4f\n", i, n_iterations,
                  acc_vec[i], kappa_vec[i]))
  }

  all_preds_combined <- bind_rows(all_preds_list)

  # Pooled predictions are used for the confusion matrix.
  # Performance intervals are calculated from iteration-level distributions.
  agg_cm <- confusionMatrix(all_preds_combined$pred, all_preds_combined$obs)

  summary_stats <- data.frame(
    n_genes = n_genes, n_samples = n_samples,
    n_iterations = n_iterations, n_folds = n_folds,
    Mean_Accuracy = mean(acc_vec), SD_Accuracy = sd(acc_vec),
    SE_Accuracy   = sd(acc_vec) / sqrt(n_iterations),
    Pctl2.5_Acc   = unname(quantile(acc_vec,   0.025)),
    Pctl97.5_Acc  = unname(quantile(acc_vec,   0.975)),
    Mean_Kappa    = mean(kappa_vec), SD_Kappa = sd(kappa_vec),
    Pctl2.5_K     = unname(quantile(kappa_vec, 0.025)),
    Pctl97.5_K    = unname(quantile(kappa_vec, 0.975)),
    Mean_AUC      = mean(auc_vec, na.rm = TRUE),
    SD_AUC        = sd(auc_vec, na.rm = TRUE),
    row.names = NULL)

  per_class <- list(
    Sensitivity = colMeans(sens_mat, na.rm = TRUE),
    Specificity = colMeans(spec_mat, na.rm = TRUE),
    PPV = colMeans(ppv_mat, na.rm = TRUE), NPV = colMeans(npv_mat, na.rm = TRUE),
    AUC = colMeans(auc_mat, na.rm = TRUE),
    Sensitivity_SD = apply(sens_mat, 2, sd, na.rm = TRUE),
    Specificity_SD = apply(spec_mat, 2, sd, na.rm = TRUE),
    PPV_SD = apply(ppv_mat, 2, sd, na.rm = TRUE),
    AUC_SD = apply(auc_mat, 2, sd, na.rm = TRUE))

  list(summary_stats = summary_stats, per_class_metrics = per_class,
       accuracy_distribution = acc_vec, kappa_distribution = kappa_vec,
       auc_distribution = auc_vec, auc_per_class_mat = auc_mat,
       sens_mat = sens_mat, spec_mat = spec_mat,
       all_predictions = all_preds_combined, aggregated_cm = agg_cm,
       last_model = last_model, n_genes = n_genes, gene_list = EnsemblIDs)
}

# Section 4.3
Expr_mat  <- DF_for_subscore
gene_sets <- lapply(final_Ensembl_list_m, function(x) x$EnsemblID)
print(sapply(gene_sets, length))

cv_dir <- out_path("cv")
dir.create(cv_dir, recursive = TRUE, showWarnings = FALSE)

all_results <- list()
for (q in names(gene_sets)) {
  t0  <- Sys.time()
  res <- mn_model(gene_sets[[q]], Expr_mat, metadata_tumour,
                  seed = 42, n_iterations = 1000, verbose = FALSE)
  saveRDS(res, file.path(cv_dir, paste0("cv_", q, "_1000it.rds")))
  
  if (q != "Q97") { res$all_predictions <- NULL; res$last_model <- NULL }
  all_results[[q]] <- res
  message(q, " done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
  gc()
}
saveRDS(all_results, file.path(cv_dir, "all_results_1000it_decay1.rds"))
comparison_table <- bind_rows(lapply(all_results, `[[`, "summary_stats"),
                              .id = "Threshold")
print(comparison_table[, c("Threshold", "n_genes", "Mean_Accuracy",
                           "Pctl2.5_Acc", "Pctl97.5_Acc", "Mean_Kappa", "Mean_AUC")])

# Section 4.4
final_model_result_50 <- all_results[["Q97"]]

print(final_model_result_50$summary_stats)
print(final_model_result_50$per_class_metrics[c("Sensitivity", "Specificity", "AUC")])

# Section 4.5
expr_50 <- Expr_mat[Ensembl_list_Q97_m, , drop = FALSE]
df_50   <- data.frame(t(expr_50))
df_50$Subtype <- factor(metadata_tumour$Subtype[
  match(rownames(df_50), metadata_tumour$Sample)],
  levels = c("CMS1", "CMS2", "CMS3", "CMS4"))
df_50 <- df_50[!is.na(df_50$Subtype), ]
stopifnot(nrow(df_50) == 298, ncol(df_50) == 51)

set.seed(42)
ctrl_final_50 <- trainControl(method = "repeatedcv", number = 5, repeats = 10,
                              classProbs = TRUE,
                              summaryFunction = multiClassSummary,
                              savePredictions = "final")

final_model_50 <- train(Subtype ~ ., data = df_50, method = "multinom",
                        trControl = ctrl_final_50,
                        tuneGrid = data.frame(decay = c(0.001, 0.01, 0.1, 0.5, 1)),
                        trace = FALSE, preProcess = c("center", "scale"),
                        metric = "Kappa")

print(final_model_50$bestTune)

stopifnot(final_model_50$bestTune$decay == DECAY_PARAM)

# Section 4.6
importance_50    <- varImp(final_model_50, scale = TRUE)   # caret scaled 0-100
df_importance_50 <- importance_50$importance

gene_map_imp <- get_gene_map(rownames(df_importance_50))

df_importance_50 <- df_importance_50 %>%
  tibble::rownames_to_column("ensembl_gene_id") %>%
  left_join(gene_map_imp, by = "ensembl_gene_id") %>%
  mutate(hgnc_symbol = ifelse(is.na(hgnc_symbol) | hgnc_symbol == "",
                              ensembl_gene_id, hgnc_symbol)) %>%
  distinct(ensembl_gene_id, .keep_all = TRUE) %>%
  arrange(dplyr::desc(Overall)) %>%
  dplyr::rename(EnsemblID = ensembl_gene_id, Gene = hgnc_symbol) %>%
  dplyr::select(EnsemblID, Gene, Overall)

stopifnot(nrow(df_importance_50) == 50, !anyDuplicated(df_importance_50$Gene))

# Ensembl -> symbol lookup for the figure scripts. Previously created inside
# figures/figure_2.R, which meant figures 3-7 silently required figure_2 to
# have been run first in the same session.
sym_map <- setNames(df_importance_50$Gene, df_importance_50$EnsemblID)
stopifnot(length(sym_map) == 50L, !anyNA(names(sym_map)))

# Section 4.7
model_genes <- sig_map$EnsemblID
stopifnot(length(model_genes) == 50, !anyDuplicated(model_genes))

# Preserve gene order for consistent predictions across external cohorts.
x_train <- scale(t(Expr_mat[model_genes, , drop = FALSE]))
y_train <- factor(metadata_tumour$Subtype[
  match(rownames(x_train), metadata_tumour$Sample)],
  levels = c("CMS1", "CMS2", "CMS3", "CMS4"))

stopifnot(identical(colnames(x_train), model_genes), nrow(x_train) == 298,
  !anyNA(x_train), !anyNA(y_train))

set.seed(42)
final_train_model_z_50 <- train(
  x = as.data.frame(x_train), y = y_train,
  method     = "multinom",
  trControl  = trainControl(method = "none"),   # nothing left to tune
  tuneGrid   = data.frame(decay = 1),           # selected in 4.5
  preProcess = NULL,                            # already z-scored above
  MaxNWts    = 5000, trace = FALSE)

## The externally-z-scored input is what makes predict_cohort()'s within-cohort
## z-scoring the matching operation at prediction time.
saveRDS(final_train_model_z_50, model_path("final_train_model_z_50.rds"))
saveRDS(model_genes,            model_path("model_genes.rds"))

# -----------------------------------------------------------------------------
# 4.8  Centred coefficient matrix
# -----------------------------------------------------------------------------
center_sum_zero <- function(fit) {
  B <- rbind(CMS1 = 0, coef(fit))
  sweep(B, 2, colMeans(B), "-")
}
coef_centred <- center_sum_zero(final_train_model_z_50$finalModel)

# -----------------------------------------------------------------------------
# 4.9  Save
# -----------------------------------------------------------------------------
saveRDS(comparison_table,      out_path("comparison_table.rds"))
saveRDS(final_model_result_50,  out_path("final_model_result_50.rds"))
saveRDS(df_importance_50,       out_path("df_importance_50.rds"))
saveRDS(sym_map,                out_path("sym_map.rds"))
write.csv(comparison_table, table_path("TableS_threshold_comparison.csv"),
          row.names = FALSE)
