# =============================================================================
# SUPPLEMENTARY FIGURE S2 - external confusion matrices
# =============================================================================
#
# Per-cohort confusion matrices for the six external cohorts.
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Section 06
# Produces : out/figures/FigureS2.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

# `subtypes` and `cms_cols` come from R/00_config.R and plot_theme.R.

# Reuse existing external predictions
if (!exists("d_all") ||
    !is.data.frame(d_all) ||
    !all(c("Cohort", "Reference", "Predicted") %in% names(d_all))) {

  d_all <- readRDS(
    out_path("external_predictions_all.rds")
  )
}

# Check required columns
stopifnot(
  is.data.frame(d_all),
  all(c(
    "Cohort",
    "Reference",
    "Predicted"
  ) %in% names(d_all))
)

# Keep labelled samples
d6 <- subset(
  d_all,
  !is.na(Reference) &
    as.character(Reference) %in% subtypes
)

# Ensure consistent CMS levels
d6$Reference <- factor(
  as.character(d6$Reference),
  levels = subtypes
)

d6$Predicted <- factor(
  as.character(d6$Predicted),
  levels = subtypes
)

# Check expected sample count
stopifnot(
  nrow(d6) == 1043L,
  !anyNA(d6$Predicted)
)
# ============================================================
# PREPARE CONFUSION MATRICES
# ============================================================

# Order cohorts by sample size. Named cohort_by_size so as not to shadow
# `cohort_order` from R/00_config.R, which is the fixed display order.
cohort_by_size <- names(
  sort(
    table(d6$Cohort),
    decreasing = TRUE
  )
)

d6$Cohort <- factor(
  as.character(d6$Cohort),
  levels = cohort_by_size
)

# Confusion matrix for each cohort
cm6 <- as.data.frame(
  with(
    d6,
    table(Cohort, Reference, Predicted)
  )
)

names(cm6)[4] <- "n"

# Total reference samples per CMS
cm6$rowtot <- ave(
  cm6$n,
  cm6$Cohort,
  cm6$Reference,
  FUN = sum
)

# Row-normalised percentages
cm6$pct <- ifelse(
  cm6$rowtot > 0,
  100 * cm6$n / cm6$rowtot,
  NA_real_
)

# Cohort labels with sample counts
ncoh <- table(d6$Cohort)

lab6 <- setNames(
  sprintf(
    "%s (n = %d)",
    names(ncoh),
    as.integer(ncoh)
  ),
  names(ncoh)
)

# ============================================================
# FIGURE S2 - External confusion matrices
# ============================================================

figS2 <- ggplot(
  cm6,
  aes(
    x = Predicted,
    y = Reference,
    fill = pct
  )
) +

  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +

  geom_text(
    aes(
      label = n,
      colour = !is.na(pct) & pct > 55
    ),
    size = 2
  ) +

  facet_wrap(
    ~ Cohort,
    nrow = 2,
    labeller = as_labeller(lab6)
  ) +

  scale_fill_gradient(
    low = "#F7F7F7",
    high = "#2F3B45",
    limits = c(0, 100),
    na.value = "white",
    name = "Row (%)"
  ) +

  scale_colour_manual(
    values = c(
      `TRUE` = "white",
      `FALSE` = "grey20"
    ),
    guide = "none"
  ) +

  scale_x_discrete(
    position = "top"
  ) +

  scale_y_discrete(
    limits = rev(subtypes)
  ) +

  labs(
    x = "Predicted CMS",
    y = "Reference CMS"
  ) +

  theme_fig +

  theme(
    panel.grid = element_blank(),

    axis.text = element_text(size = 6),

    strip.background = element_blank(),

    strip.text = element_text(
      size = 7,
      face = "bold"
    ),

    legend.position = "bottom",

    legend.key.height = grid::unit(2.5, "mm"),

    legend.key.width = grid::unit(10, "mm"),

    legend.title = element_text(size = 6),

    legend.text = element_text(size = 5.5),

    panel.spacing = grid::unit(2.5, "mm")
  )

figS2

save_figure(figS2, figure_path("FigureS2"), width = 160, height = 120,
            dpi = 350, device = "tiff")
