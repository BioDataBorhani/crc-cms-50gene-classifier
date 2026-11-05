# =============================================================================
# SUPPLEMENTARY FIGURE S1 - signature-size sensitivity
# =============================================================================
#
# a  internal cross-validated accuracy across the ten thresholds
# b  external accuracy and kappa across the same thresholds
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Sections 04, 06
# Produces : out/figures/FigureS1.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))


# Reuse the internal comparison results
if (!exists("comparison_table") ||
    !is.data.frame(comparison_table)) {

  comparison_table <- readRDS(
    out_path("comparison_table.rds")
  )
}

# Reuse external validation results
# Prefer the existing cr object from Figure 4
if (exists("cr") &&
    is.list(cr) &&
    is.data.frame(cr$ext_by_q)) {

  ext_by_q <- cr$ext_by_q

} else if (!exists("ext_by_q") ||
           !is.data.frame(ext_by_q)) {

  ext_by_q <- readRDS(
    out_path("ext_by_q.rds")
  )
}

# Selected threshold
PRIMARY <- "Q97"

# Check required columns
stopifnot(
  is.data.frame(comparison_table),
  is.data.frame(ext_by_q),

  all(c(
    "Threshold",
    "n_genes",
    "Mean_Accuracy",
    "Pctl2.5_Acc",
    "Pctl97.5_Acc"
  ) %in% names(comparison_table)),

  all(c(
    "Threshold",
    "n_genes",
    "Acc",
    "n_labelled",
    "Cohort"
  ) %in% names(ext_by_q))
)

# Number of genes at Q97
ng97 <- comparison_table$n_genes[
  as.character(comparison_table$Threshold) == PRIMARY
]

stopifnot(length(ng97) == 1L)

# ============================================================
# PREPARE PLOTTING DATA
# ============================================================

# Pooled external accuracy across signature sizes
pool <- do.call(
  rbind,
  lapply(
    split(ext_by_q, ext_by_q$Threshold),
    function(z) {

      data.frame(
        Threshold = as.character(z$Threshold[1]),
        n_genes = z$n_genes[1],
        Acc = sum(z$Acc * z$n_labelled) /
              sum(z$n_labelled)
      )
    }
  )
)

# Internal cross-validation accuracy
ct <- data.frame(
  n_genes = comparison_table$n_genes,
  Acc = 100 * comparison_table$Mean_Accuracy,
  Lo = 100 * comparison_table$Pctl2.5_Acc,
  Hi = 100 * comparison_table$Pctl97.5_Acc
)

# Ensure the lines follow increasing signature size
pool <- pool[order(pool$n_genes), ]
ct <- ct[order(ct$n_genes), ]

# Shared x-axis settings
xsc <- list(
  scale_x_continuous(
    transform = "log2",
    breaks = c(17, 33, 50, 82, 115, 164)
  ),
  geom_vline(
    xintercept = ng97,
    linetype = "dotted",
    colour = "grey55",
    linewidth = 0.3
  )
)
# ============================================================
# PANEL S1a - Internal vs pooled external accuracy
# ============================================================

panel_s1a <- ggplot() +
  xsc +

  geom_ribbon(
    data = ct,
    aes(
      x = n_genes,
      ymin = Lo,
      ymax = Hi
    ),
    fill = "grey88"
  ) +

  geom_line(
    data = ct,
    aes(x = n_genes, y = Acc),
    colour = "#2F3B45",
    linewidth = 0.5
  ) +

  geom_point(
    data = ct,
    aes(x = n_genes, y = Acc),
    colour = "#2F3B45",
    size = 0.9
  ) +

  geom_line(
    data = pool,
    aes(x = n_genes, y = Acc),
    colour = "#0071B1",
    linewidth = 0.5
  ) +

  geom_point(
    data = pool,
    aes(x = n_genes, y = Acc),
    colour = "#0071B1",
    size = 0.9
  ) +

  annotate(
    "text",
    x = 164,
    y = max(ct$Acc),
    label = "Internal cross-validation",
    hjust = 1,
    vjust = -0.9,
    size = 2.1,
    colour = "#2F3B45"
  ) +

  annotate(
    "text",
    x = 164,
    y = max(pool$Acc),
    label = "Pooled external",
    hjust = 1,
    vjust = 1.9,
    size = 2.1,
    colour = "#0071B1"
  ) +

  annotate(
    "text",
    x = ng97,
    y = -Inf,
    label = PRIMARY,
    hjust = -0.2,
    vjust = -0.6,
    size = 2.1,
    colour = "grey35"
  ) +

  labs(
    x = "Genes in signature",
    y = "Accuracy (%)",
    tag = "a"
  ) +

  theme_fig +

  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 7, face = "bold"),
    plot.margin = ggplot2::margin(2, 18, 2, 2)
  )

panel_s1a <- panel_s1a +
  coord_cartesian(clip = "off")
panel_s1a

# ============================================================
# PANEL S1b - Accuracy by external cohort
# ============================================================

# Labels at Q90, as in the original figure
lab_r <- subset(
  ext_by_q,
  as.character(Threshold) == "Q90"
)

panel_s1b <- ggplot(
  ext_by_q,
  aes(
    x = n_genes,
    y = Acc,
    group = Cohort
  )
) +

  xsc +

  geom_line(
    colour = "grey55",
    linewidth = 0.35
  ) +

  geom_point(
    size = 0.7,
    colour = "grey40"
  ) +

  geom_text(
    data = lab_r,
    aes(label = Cohort),
    hjust = -0.12,
    size = 1.9,
    colour = "grey25"
  ) +

  scale_y_continuous(
    breaks = seq(50, 100, 10)
  ) +

  coord_cartesian(
    clip = "off"
  ) +

  labs(
    x = "Genes in signature",
    y = "Accuracy (%)",
    tag = "b"
  ) +

  theme_fig +

  theme(
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 6),
    axis.title = element_text(size = 7, face = "bold"),
    plot.margin = ggplot2::margin(2, 18, 2, 2)
  )
  
panel_s1b

figS1 <- (panel_s1a / panel_s1b) +
  plot_layout(heights = c(1.1, 0.80))
figS1
save_figure(figS1, figure_path("FigureS1"), width = 120, height = 180,
            dpi = 350, device = "tiff")
