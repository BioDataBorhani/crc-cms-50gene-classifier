# =============================================================================
# FIGURE 3 - internal performance
# =============================================================================
#
# a  model coefficients and their bootstrap stability
# b  one-versus-rest ROC curves
# c  pooled cross-validated confusion matrix
# d  internal benchmarking against reference points and alternative learners
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Sections 04, 05
# Produces : out/figures/Figure3.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))


# ============================================================
# 1. Existing results
# ============================================================

required <- c(
  "final_model_result_50",
  "B",
  "coef_max",
  "sym_map",
  "coef_stab",
  "cms_cols",
  "theme_fig",
  "boot_oob_randall",
  "boot_oob_rand",
  "boot_oob_nested",
  "boot_oob_fixed",
  "res2",
  "ext_bench"
)

require_objects(required, script = "analysis/05_internal_benchmarks.R")

fig3_model <- final_model_result_50
# `subtypes` comes from R/00_config.R; cms_cols must agree with it.
stopifnot(identical(names(cms_cols), subtypes))

stopifnot(
  identical(rownames(B), subtypes),
  ncol(B) == 50L,
  setequal(colnames(B), coef_max$EnsemblID),
  setequal(colnames(B), coef_stab$EnsemblID),
  all(colnames(B) %in% names(sym_map))
)

# ============================================================
# 2. FIGURE 3a - Coefficients and bootstrap stability
# ============================================================

# ------------------------------------------------------------
# 2.1 Prepare plotting data from existing results
# ------------------------------------------------------------

# Preserve the order currently stored in coef_max.
# The exact original ordering cannot be verified from the export.

gene_order <- unname(
  sym_map[as.character(coef_max$EnsemblID)]
)

stopifnot(
  length(gene_order) == 50L,
  !anyNA(gene_order),
  !anyDuplicated(gene_order)
)

coef_cms <- as.data.frame(as.table(B))
names(coef_cms) <- c("Subtype", "EnsemblID", "Beta")

coef_cms$Gene <- factor(
  unname(sym_map[as.character(coef_cms$EnsemblID)]),
  levels = gene_order
)

coef_cms$Peak <- factor(
  coef_max$Peak[
    match(coef_cms$EnsemblID, coef_max$EnsemblID)
  ],
  levels = subtypes
)

coef_cms$Subtype <- factor(
  coef_cms$Subtype,
  levels = subtypes
)

# Reuse the existing stability values
coef_stab$Gene <- factor(
  unname(sym_map[as.character(coef_stab$EnsemblID)]),
  levels = gene_order
)

coef_stab$Peak <- factor(
  coef_max$Peak[
    match(coef_stab$EnsemblID, coef_max$EnsemblID)
  ],
  levels = subtypes
)

# ------------------------------------------------------------
# 2.2 Validate plotting data
# ------------------------------------------------------------

stopifnot(
  nrow(coef_cms) == 200L,
  nrow(coef_stab) == 50L,
  !anyNA(coef_cms$Beta),
  !anyNA(coef_cms$Gene),
  !anyNA(coef_cms$Peak),
  !anyNA(coef_stab$Gene),
  !anyNA(coef_stab$Peak),
  !anyNA(coef_stab$Stability),
  all(coef_stab$Stability >= 0),
  all(coef_stab$Stability <= 100),
  identical(levels(coef_cms$Gene), levels(coef_stab$Gene))
)

peak_check <- unique(coef_cms[, c("EnsemblID", "Peak")])

stopifnot(
  all(
    as.character(
      peak_check$Peak[
        match(coef_stab$EnsemblID, peak_check$EnsemblID)
      ]
    ) == as.character(coef_stab$Peak)
  )
)

cat("Figure 3a: plotting data verified\n")

# ------------------------------------------------------------
# 2.3 Coefficient heatmap
# ------------------------------------------------------------

lim <- 0.5

panel_3a <- ggplot(
  coef_cms,
  aes(x = Subtype, y = Gene, fill = Beta)
) +
  geom_tile(
    colour = "white",
    linewidth = 0.15
  ) +
  facet_grid(
    Peak ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    limits = c(-lim, lim),
    breaks = c(-0.5, -0.25, 0, 0.25, 0.5),
    oob = scales::squish,
    name = "Coefficient"
  ) +
  scale_x_discrete(
    position = "top",
    expand = c(0, 0)
  ) +
  scale_y_discrete(
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL,
    tag = "a"
  ) +
  guides(
    fill = guide_colourbar(
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(28, "mm"),
      barheight = unit(2.2, "mm")
    )
  ) +
  theme_fig +
  theme(
    axis.title.x.top = element_text(size = 5),
    axis.text.y = element_text(size = 5, face = "italic"),
    axis.text.x = element_text(size = 7),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      size = 6,
      face = "bold"
    ),
    strip.background = element_blank(),
    legend.title = element_text(size = 5.5),
    legend.text = element_text(size = 5.5),
    legend.position = "bottom",
    legend.margin = ggplot2::margin(0, 0, 0, 0),
    plot.margin = ggplot2::margin(2, 1, 2, 2)
  )

# ------------------------------------------------------------
# 2.4 Bootstrap stability bars
# ------------------------------------------------------------

panel_3a_stab <- ggplot(
  coef_stab,
  aes(x = Stability, y = Gene, fill = Peak)
) +
  geom_col(width = 0.75) +
  facet_grid(
    Peak ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_fill_manual(
    values = cms_cols,
    guide = "none"
  ) +
  scale_x_continuous(
    position = "top",
    limits = c(0, 100),
    breaks = c(0, 50, 100)
  ) +
  scale_y_discrete(
    expand = c(0, 0)
  ) +
  labs(
    x = "Stability (%)",
    y = NULL
  ) +
  theme_fig +
  theme(
    axis.title.x.top = element_text(size = 5),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 6),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.background = element_blank(),
    plot.margin = ggplot2::margin(2, 2, 2, 0)
  )

# ------------------------------------------------------------
# 2.5 Combine Figure 3a
# ------------------------------------------------------------

panel_3a_full <- panel_3a +
  patchwork::free(
    panel_3a_stab,
    type = "space",
    side = "t"
  ) +
  plot_layout(
    widths = c(2, 0.85),
    guides = "collect"
  ) &
  theme(legend.position = "none")

print(panel_3a_full)

# ============================================================
# 3. FIGURE 3b - ROC curves
# ============================================================

# Reuse existing cross-validation predictions

final_preds <- fig3_model$all_predictions

stopifnot(
  all(subtypes %in% names(final_preds)),
  all(c("obs", "pred", "iteration") %in% names(final_preds)),
  identical(levels(final_preds$obs), subtypes)
)

fpr_grid <- seq(0, 1, length.out = 201)

# Interpolate ROC values on a common FPR grid
tpr_on_grid <- function(prob_scores, binary_obs) {

  o <- order(prob_scores, decreasing = TRUE)
  b <- binary_obs[o]

  approx(
    x = c(0, cumsum(!b) / sum(!b)),
    y = c(0, cumsum(b) / sum(b)),
    xout = fpr_grid,
    ties = max,
    rule = 2
  )$y
}

iter_idx <- split(
  seq_len(nrow(final_preds)),
  final_preds$iteration
)

roc_list <- lapply(subtypes, function(cls) {

  m <- vapply(iter_idx, function(ii) {

    d <- final_preds[ii, , drop = FALSE]

    tpr_on_grid(
      d[[cls]],
      d$obs == cls
    )

  }, numeric(length(fpr_grid)))

  data.frame(
    FPR = fpr_grid,
    TPR = rowMeans(m),
    lo = apply(m, 1, quantile, 0.025),
    hi = apply(m, 1, quantile, 0.975),
    Subtype = cls
  )
})

roc_df <- dplyr::bind_rows(roc_list)

roc_df$Subtype <- factor(
  roc_df$Subtype,
  levels = subtypes
)

# Existing AUC results
auc_cls <- fig3_model$per_class_metrics$AUC[subtypes]
mean_auc <- fig3_model$summary_stats$Mean_AUC

stopifnot(
  length(auc_cls) == length(subtypes),
  !anyNA(auc_cls),
  is.finite(mean_auc)
)

leg_lab <- sprintf("%s  %.3f", subtypes, auc_cls)

panel_3b <- ggplot(
  roc_df,
  aes(x = FPR, y = TPR, colour = Subtype, fill = Subtype)
) +
  geom_ribbon(
    aes(ymin = lo, ymax = hi),
    alpha = 0.20,
    colour = NA,
    show.legend = FALSE
  ) +
  geom_line(linewidth = 0.7) +
  annotate(
    "text",
    x = 0.65,
    y = 0.03,
    hjust = 0,
    vjust = 0,
    size = 1.9,
    label = sprintf("Macro AUC = %.3f", mean_auc)
  ) +
  scale_colour_manual(
    values = cms_cols,
    labels = leg_lab,
    name = NULL
  ) +
  scale_fill_manual(
    values = cms_cols,
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  labs(
    x = "False positive rate (1 \u2212 specificity)",
    y = "True positive rate (sensitivity)",
    tag = "b"
  ) +
  theme_fig +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank(),
    legend.position = "inside",
    legend.position.inside = c(0.84, 0.90),
    legend.background = element_rect(
      fill = "white",
      colour = NA
    ),
    legend.key.size = unit(1.8, "mm"),
    legend.text = element_text(size = 5)
  )

# ROC zoom
panel_3b_zoom <- panel_3b +
  coord_cartesian(
    xlim = c(0, 0.20),
    ylim = c(0.80, 1),
    expand = FALSE
  ) +
  scale_x_continuous(
    breaks = c(0, 0.1, 0.2),
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    breaks = c(0.8, 0.9, 1.0),
    labels = scales::percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL,
    tag = NULL
  ) +
  theme(
    legend.position = "none",
    aspect.ratio = 1,
    axis.text = element_text(size = 5),
    plot.background = element_rect(
      fill = "white",
      linewidth = 0.3
    ),
    plot.margin = ggplot2::margin(1, 1, 1, 1)
  )

panel_3b_full <- panel_3b +
  patchwork::inset_element(
    panel_3b_zoom,
    left = 0.20,
    bottom = 0.08,
    right = 0.99,
    top = 0.78
  )

print(panel_3b_full)

# ============================================================
# 4. FIGURE 3c - Confusion matrix
# ============================================================

# Reuse the stored confusion matrix
cm_tab <- fig3_model$aggregated_cm$table

n_iter <- fig3_model$summary_stats$n_iterations
n_samples <- fig3_model$summary_stats$n_samples

stopifnot(
  sum(cm_tab) == n_iter * n_samples,
  identical(dim(cm_tab), c(4L, 4L)),
  identical(rownames(cm_tab), subtypes),
  identical(colnames(cm_tab), subtypes)
)

cm_pct <- round(
  prop.table(cm_tab, 2) * 100,
  1
)

ref_n <- round(
  colSums(cm_tab) / n_iter
)

cm_df <- as.data.frame(
  as.table(cm_pct),
  stringsAsFactors = FALSE
)

names(cm_df) <- c(
  "Predicted",
  "Reference",
  "Pct"
)

cm_df$Predicted <- factor(
  cm_df$Predicted,
  levels = subtypes
)

cm_df$Reference <- factor(
  cm_df$Reference,
  levels = subtypes
)

ref_lab <- setNames(
  sprintf("%s (n = %d)", subtypes, ref_n),
  subtypes
)

panel_3c <- ggplot(
  cm_df,
  aes(x = Predicted, y = Reference, fill = Pct)
) +
  geom_tile(
    colour = "white",
    linewidth = 0.5
  ) +
  geom_text(
    aes(
      label = sprintf("%.1f", Pct),
      colour = Pct > 55
    ),
    size = 2.2,
    show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c(
      `TRUE` = "white",
      `FALSE` = "grey25"
    )
  ) +
  scale_fill_gradient(
    low = "white",
    high = "#2F3B45",
    limits = c(0, 100),
    guide = "none"
  ) +
  scale_x_discrete(
    position = "top",
    expand = c(0, 0)
  ) +
  scale_y_discrete(
    limits = rev(subtypes),
    labels = ref_lab[rev(subtypes)],
    expand = c(0, 0)
  ) +
  labs(
    x = "Predicted CMS",
    y = "Reference CMS",
    tag = "c"
  ) +
  theme_fig +
  theme(
    aspect.ratio = 1,
    panel.grid = element_blank(),
    panel.border = element_blank(),
    axis.ticks = element_blank(),
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 7)
  )

print(panel_3c)

# ============================================================
# Figure 3d - Internal benchmarking
# Reuse existing results; no model fitting
# ============================================================


# 1. Summary helper
summarise_accuracy <- function(x, label, group) {
  x <- x[is.finite(x)]

  data.frame(
    Group = group,
    Method = label,
    Mean = 100 * mean(x),
    Lower = 100 * unname(quantile(x, 0.025)),
    Upper = 100 * unname(quantile(x, 0.975))
  )
}

# 2. Reference benchmarks
ref_df <- rbind(
  summarise_accuracy(
    perm_acc,
    "Permuted labels",
    "Reference"
  ),
  data.frame(
    Group = "Reference",
    Method = "No-information rate",
    Mean = 100 * max(prop.table(table(cms_labels))),
    Lower = NA_real_,
    Upper = NA_real_
  )
)

# 3. Gene-set benchmarks
gene_df <- rbind(
  summarise_accuracy(
    boot_oob_randall,
    "Random transcriptome",
    "Gene set"
  ),
  summarise_accuracy(
    boot_oob_rand,
    "Random DE candidates",
    "Gene set"
  ),
  summarise_accuracy(
    boot_oob_nested,
    "Q97 nested selection",
    "Gene set"
  ),
  summarise_accuracy(
    boot_oob_fixed,
    "Q97 fixed signature",
    "Gene set"
  )
)

# 4. Alternative algorithms
algorithm_names <- c(
  "SVM" = "SVM~Accuracy",
  "Random forest" = "RF~Accuracy",
  "Elastic net" = "ElasticNet~Accuracy",
  "Tuned MLR" = "MLR_tuned~Accuracy",
  "Deployed MLR" = "MLR~Accuracy"
)

algorithm_df <- do.call(
  rbind,
  lapply(names(algorithm_names), function(method) {
    summarise_accuracy(
      res2$values[[algorithm_names[[method]]]],
      method,
      "Algorithm"
    )
  })
)

# 5. CMScaller benchmarks
cms_row <- ext_bench[
  ext_bench$Method == "CMScaller (NTP)",
]

stopifnot(nrow(cms_row) == 1L)

# Reconstruct approximate correct counts from rounded percentages
n_total <- 298L
n_called <- cms_row$n_called

correct_called <- round(
  n_called * cms_row$Acc_called / 100
)

cms_ci_called <- binom.test(
  correct_called,
  n_called
)$conf.int

cms_ci_all <- binom.test(
  correct_called,
  n_total
)$conf.int

cms_df <- data.frame(
  Group = "CMScaller",
  Method = c(
    "All tumours",
    "Classified tumours"
  ),
  Mean = c(
    cms_row$Acc_all298,
    cms_row$Acc_called
  ),
  Lower = 100 * c(
    cms_ci_all[1],
    cms_ci_called[1]
  ),
  Upper = 100 * c(
    cms_ci_all[2],
    cms_ci_called[2]
  )
)

# 6. Combine
plot_3d <- rbind(
  ref_df,
  gene_df,
  algorithm_df,
  cms_df
)

# Preserve intended ordering
plot_3d$Group <- factor(
  plot_3d$Group,
  levels = c(
    "Reference",
    "Gene set",
    "Algorithm",
    "CMScaller"
  )
)

plot_3d$Method <- factor(
  plot_3d$Method,
  levels = rev(unique(plot_3d$Method))
)

# 7. Plot
panel_3d <- ggplot(
  plot_3d,
  aes(x = Mean, y = Method)
) +
  geom_segment(
    aes(
      x = Lower,
      xend = Upper,
      yend = Method
    ),
    colour = "grey55",
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  geom_point(
    aes(colour = Method == "Deployed MLR"),
    size = 1.7
  ) +
  scale_colour_manual(
    values = c(
      "TRUE" = "black",
      "FALSE" = "grey55"
    ),
    guide = "none"
  ) +
  facet_grid(
    Group ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_x_continuous(
    limits = c(30, 105),
    breaks = seq(0, 100, 20),
    labels = function(x) paste0(x, "%")
  ) +
  labs(
    x = "Accuracy",
    y = NULL,
    tag = "d"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 6),
    axis.text.x = element_text(size = 6),
    axis.title.x = element_text(size = 7),
    strip.placement = "outside",
    strip.text.y.left = element_text(
      angle = 0,
      size = 6,
      face = "bold"
    ),
    strip.background = element_blank()
  )

print(panel_3d)

# ============================================================
# 6. COMBINE FIGURE 3
# ============================================================

right <- patchwork::wrap_elements(full = panel_3b_full) /
         patchwork::wrap_elements(full = panel_3c) +
  plot_layout(heights = c(1, o.90))

top <- patchwork::wrap_elements(full = panel_3a_full) | right
top <- top + plot_layout(widths = c(1.3, 1))

 
fig3 <- top / patchwork::free(panel_3d, side = "l") +
  plot_layout(heights = c(2.3, 1.2))

fig3

save_figure(fig3, figure_path("Figure3"), width = 180, height = 190, dpi = 350, device = "tiff")
