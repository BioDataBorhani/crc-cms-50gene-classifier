# =============================================================================
# FIGURE 4 - internal and external validation
# =============================================================================
#
# a  accuracy and kappa per cohort, internal and external
# b  per-subtype sensitivity across the six external cohorts
# c  pooled external confusion matrix
# d  the 50-gene classifier against CMScaller, paired per cohort
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Sections 04, 06
# Produces : out/figures/Figure4.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

required <- c(
  "final_model_result_50",
  "cms_cols",
  "theme_fig",
  "subtypes",
  "cr",
  "fig4_all",
  "bench4",
  "cms_pred_list"
)

require_objects(required, script = "analysis/06_external_validation.R")

PRIMARY <- cr$primary

ord_ext <- c(
  "GSE39582",
  "KAP230608",
  "GSE14333",
  "GSE37892",
  "CPTAC",
  "GSE86562"
)

ord <- c("TCGA (internal CV)", ord_ext)

stopifnot(PRIMARY == "Q97")

# Reuse existing confusion matrices
cm_list <- cr$cm_by_q[[PRIMARY]]

# Reuse existing external validation data
ext_q <- subset(
  cr$ext_by_q,
  Threshold == PRIMARY
)

ext_q <- ext_q[
  match(ord_ext, as.character(ext_q$Cohort)),
]

# Preserve cohort ordering
fig4_all$Cohort <- factor(
  fig4_all$Cohort,
  levels = rev(ord)
)

row_lab <- setNames(
  sub("\\(internal CV\\)", "", ord),
  ord
)

# ============================================================
# FIGURE 4a - Accuracy and Cohen's kappa
# ============================================================

base <- fig4_all[
  ,
  c("Cohort", "Platform", "N_labelled")
]

long <- rbind(
  transform(
    base,
    Metric = "Accuracy (%)",
    value = fig4_all$Accuracy,
    lo = fig4_all$Acc_lo,
    hi = fig4_all$Acc_hi,
    ref = fig4_all$NIR
  ),
  transform(
    base,
    Metric = "Cohen's \u03ba",
    value = fig4_all$Kappa,
    lo = fig4_all$K_lo,
    hi = fig4_all$K_hi,
    ref = NA_real_
  )
)

long$Internal <- grepl(
  "internal",
  as.character(long$Cohort)
)

long$Platform <- factor(
  long$Platform,
  levels = c(
    "Microarray",
    "RNA-seq",
    "RNA Access"
  )
)

vref <- data.frame(
  Metric = c(
    "Accuracy (%)",
    "Cohen's \u03ba"
  ),
  x = c(
    fig4_all$Accuracy[
      fig4_all$Cohort == "TCGA (internal CV)"
    ],
    fig4_all$Kappa[
      fig4_all$Cohort == "TCGA (internal CV)"
    ]
  )
)

met <- as.character(unique(long$Metric))

acc <- grep("Accur", met, value = TRUE)
kap <- setdiff(met, acc)

lim4a <- data.frame(
  Metric = c(acc, acc, kap, kap),
  Cohort = as.character(long$Cohort)[1],
  value = c(34, 100, 0.15, 0.95)
)

panel_4a <- ggplot(
  long,
  aes(x = value, y = Cohort)
) +
  geom_blank(data = lim4a) +
  geom_vline(
    data = vref,
    aes(xintercept = x),
    linetype = "dotted",
    colour = "grey55",
    linewidth = 0.3
  ) +
  geom_hline(
    yintercept = 6.5,
    colour = "grey80",
    linewidth = 0.3
  ) +
  geom_linerange(
    aes(xmin = lo, xmax = hi),
    colour = "grey45",
    linewidth = 0.4,
    na.rm = TRUE
  ) +
  geom_point(
    aes(x = ref),
    shape = 124,
    size = 3.2,
    colour = "grey25",
    position = position_nudge(y = 0.22),
    na.rm = TRUE
  ) +
  geom_point(
    aes(shape = Platform, colour = Internal),
    size = 1.6
  ) +
  scale_shape_manual(
    values = c(
      Microarray = 16,
      `RNA-seq` = 17,
      `RNA Access` = 0
    ),
    name = NULL
  ) +
  scale_colour_manual(
    values = c(
      `TRUE` = "#2F3B45",
      `FALSE` = "grey35"
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = function(r) {
      if (max(r, na.rm = TRUE) > 2) {
        seq(40, 100, 20)
      } else {
        seq(0.2, 0.8, 0.2)
      }
    }
  ) +
  scale_y_discrete(labels = row_lab) +
  facet_grid(
    . ~ Metric,
    scales = "free_x",
    switch = "x"
  ) +
  labs(
    x = NULL,
    y = NULL,
    tag = "a"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 6),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(
      size = 7,
      face = "bold"
    ),
    legend.position = "none"
  )
panel_4a

# ============================================================
# FIGURE 4b - Prepare existing sensitivity data
# ============================================================

# Prefer the sensitivity data saved in cr
if (is.data.frame(cr$sens_df)) {

  sens_df <- cr$sens_df

} else {

  # Reconstruct from existing confusion matrices
  # No model fitting or predictions are repeated

  sens_df <- do.call(
    rbind,
    lapply(ord_ext, function(k) {

      cm <- cm_list[[k]]

      data.frame(
        Cohort = k,
        Subtype = subtypes,
        Sens = 100 * as.numeric(
          cm$byClass[, "Sensitivity"]
        ),
        N = as.numeric(colSums(cm$table)),
        row.names = NULL
      )
    })
  )
}

# Check the required columns
stopifnot(
  is.data.frame(sens_df),
  all(c("Cohort", "Subtype", "Sens", "N") %in% names(sens_df))
)

# Preserve cohort ordering
sens_df$Cohort <- factor(
  as.character(sens_df$Cohort),
  levels = levels(long$Cohort)
)

sens_df$Subtype <- factor(
  as.character(sens_df$Subtype),
  levels = subtypes
)

sens_df$Small <- sens_df$N < 10

# ============================================================
# FIGURE 4b - Per-class sensitivity
# ============================================================

# sens_df is prepared above. The export carried a second, unreachable copy of
# this block here, guarded by if (!exists("sens_df")) and if (is.null(sens_df)),
# both of which were already FALSE, plus a third idempotent assignment of
# sens_df$Small. All removed.

int_sens <- data.frame(
  Subtype = factor(
    subtypes,
    levels = subtypes
  ),
  Sens = 100 * as.numeric(
    final_model_result_50$per_class_metrics$Sensitivity[subtypes]
  )
)

panel_4b <- ggplot(
  sens_df,
  aes(x = Sens, y = Cohort)
) +
  geom_vline(
    data = int_sens,
    aes(xintercept = Sens, colour = Subtype),
    linetype = "dotted",
    linewidth = 0.4,
    show.legend = FALSE
  ) +
  geom_point(
    aes(
      size = N,
      colour = Subtype,
      shape = Small
    ),
    stroke = 0.4
  ) +
  facet_grid(. ~ Subtype) +
  scale_colour_manual(
    values = cms_cols,
    guide = "none"
  ) +
  scale_size_area(
    max_size = 3,
    breaks = c(1, 10, 50, 200),
    name = "Tumours in class"
  ) +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 50, 100),
    expand = expansion(mult = 0)
  ) +
  labs(
    x = "Sensitivity (%)",
    y = NULL,
    tag = "b"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.spacing.x = unit(2.5, "mm"),
    axis.text.x = element_text(size = 6),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 7,
      face = "bold"
    ),
    legend.position = "none"
  )

panel_4b

# ============================================================
# FIGURE 4c - Pooled external confusion matrix
# ============================================================

# Reuse cm_pool if already calculated
if (!exists("cm_pool")) {
  cm_pool <- Reduce(
    `+`,
    lapply(cm_list, function(x) x$table)
  )
}

stopifnot(
  sum(cm_pool) == sum(ext_q$n_labelled)
)

pool_pct <- round(
  prop.table(cm_pool, 2) * 100,
  1
)

ref_n_ext <- colSums(cm_pool)

ref_lab_ext <- setNames(
  sprintf(
    "%s (n = %d)",
    subtypes,
    ref_n_ext
  ),
  subtypes
)

pool_df <- as.data.frame(
  as.table(pool_pct),
  stringsAsFactors = FALSE
)

names(pool_df) <- c(
  "Predicted",
  "Reference",
  "Pct"
)

pool_df$Predicted <- factor(
  pool_df$Predicted,
  levels = subtypes
)

pool_df$Reference <- factor(
  pool_df$Reference,
  levels = subtypes
)

panel_4c <- ggplot(
  pool_df,
  aes(
    x = Predicted,
    y = Reference,
    fill = Pct
  )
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
    size = 2.6,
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
    labels = ref_lab_ext[rev(subtypes)],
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

panel_4c

# ============================================================
# FIGURE 4d - Comparison with CMScaller
# ============================================================

lab <- subset(
  cr$pred_long,
  Threshold == PRIMARY & Status == "Labelled"
)

lab$Cohort <- factor(
  as.character(lab$Cohort),
  levels = ord_ext
)

stopifnot(
  all(ord_ext %in% names(cms_pred_list))
)

kap <- function(p, r) {

  ok <- !is.na(p)

  caret::confusionMatrix(
    factor(p[ok], levels = subtypes),
    factor(r[ok], levels = subtypes)
  )$overall[["Kappa"]]
}

n_lab <- setNames(
  sprintf(
    "%s (n = %d)",
    ord_ext,
    as.integer(table(lab$Cohort)[ord_ext])
  ),
  ord_ext
)

d4 <- do.call(
  rbind,
  lapply(ord_ext, function(k) {

    d <- subset(lab, Cohort == k)

    p <- as.character(
      cms_pred_list[[k]][d$Sample]
    )

    r <- as.character(d$Reference)

    data.frame(
      Cohort = k,
      Method = rep(
        c("50-gene MLR", "CMScaller"),
        each = 2
      ),
      Metric = rep(
        c(
          "Agreement among assigned calls (kappa)",
          "Correct calls per labelled tumour (%)"
        ),
        2
      ),
      Value = c(
        kap(as.character(d$Predicted), r),
        100 * mean(d$Correct),
        kap(p, r),
        100 * mean(!is.na(p) & p == r)
      )
    )
  })
)

d4$Cohort <- factor(
  n_lab[as.character(d4$Cohort)],
  levels = rev(n_lab[ord_ext])
)

d4$Method <- factor(
  d4$Method,
  levels = c(
    "CMScaller",
    "50-gene MLR"
  )
)

panel_4d <- ggplot(
  d4,
  aes(
    x = Value,
    y = Cohort,
    colour = Method,
    shape = Method
  )
) +
  geom_line(
    aes(group = Cohort),
    colour = "grey75",
    linewidth = 0.3
  ) +
  geom_point(size = 1.6) +
  facet_wrap(
    ~ Metric,
    scales = "free_x",
    labeller = as_labeller(
      c(
        `Agreement among assigned calls (kappa)` =
          "Cohen's \u03ba (assigned calls)",
        `Correct calls per labelled tumour (%)` =
          "Correct calls (%)"
      )
    )
  ) +
  scale_colour_manual(
    values = c(
      `50-gene MLR` = "#2F3B45",
      CMScaller = "blue"
    )
  ) +
  scale_shape_manual(
    values = c(
      `50-gene MLR` = 16,
      CMScaller = 17
    )
  ) +
  labs(
    x = NULL,
    y = NULL,
    tag = "d"
  ) +
  theme_fig +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 6),
    panel.grid.major.y = element_blank()
  )

panel_4d
## Combining

right <- patchwork::wrap_elements(full = panel_4b) /
         patchwork::wrap_elements(full = panel_4d) +
  plot_layout(heights = c(1, 1))
  
left <- patchwork::wrap_elements(full = panel_4a) /
        patchwork::wrap_elements(full = panel_4c) +
  plot_layout(heights = c(1, 1))

fig4 <- left | right
fig4

save_figure(fig4, figure_path("Figure4"), width = 180, height = 180,
            dpi = 350, device = "tiff")

