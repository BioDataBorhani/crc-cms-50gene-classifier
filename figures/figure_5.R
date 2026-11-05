# =============================================================================
# FIGURE 5 - confidence, calibration and selective classification
# =============================================================================
#
# a  maximum predicted probability by concordance group
# b  predicted subtype composition of the tumours the reference declined
# c  calibration of the maximum probability
# d  accuracy against coverage, with the pre-specified tau = 0.70 marked
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Sections 06, 07
# Produces : out/figures/Figure5.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

required <- c(
  "fig5_dat",
  "ref_list",
  "ord_ext",
  "subtypes",
  "cms_cols",
  "theme_fig"
)

# `required` was declared here but never checked, so an absent object only
# surfaced later as an opaque error. See DISCREPANCIES.md, item 9.
require_objects(required, script = "analysis/07_confidence_and_clinical.R")

# Section 7.2 builds the fig5_dat that carries Correct and Group; Section 6.9
# builds a different object of the same name without them.
fig5_dat <- restore_object("fig5_dat", out_path("fig5_dat_confidence.rds"),
                           validate = function(x)
                             all(c("Correct", "MaxProb", "Status") %in% names(x)))

# Reconstruct Group from existing classifications
fig5_dat$Group <- factor(
  ifelse(
    fig5_dat$Status == "Unclassified",
    "Reference unassigned",
    ifelse(
      fig5_dat$Status != "Labelled",
      NA_character_,
      ifelse(
        fig5_dat$Correct,
        "Concordant",
        "Discordant"
      )
    )
  ),
  levels = c(
    "Concordant",
    "Discordant",
    "Reference unassigned"
  )
)

lab <- subset(
  fig5_dat,
  Status == "Labelled"
)

unas <- subset(
  fig5_dat,
  Status == "Unclassified"
)

# ============================================================
# FIGURE 5a
# ============================================================

pa_dat <- as.data.frame(
  table(
    Cohort = unas$Cohort,
    Predicted = unas$Predicted
  )
)

pa_dat$Predicted <- factor(
  pa_dat$Predicted,
  levels = subtypes
)

panel_5a <- ggplot(
  pa_dat,
  aes(
    y = Cohort,
    x = Freq,
    fill = Predicted
  )
) +
  geom_col(
    width = 0.7,
    colour = "white",
    linewidth = 0.2,
    position = position_stack(reverse = TRUE)
  ) +
  scale_fill_manual(
    values = cms_cols,
    guide = "none"
  ) +
  scale_y_discrete(
    limits = rev(ord_ext),
    labels = function(x) {
      sprintf(
        "%s (%d)",
        x,
        tapply(
          pa_dat$Freq,
          pa_dat$Cohort,
          sum
        )[x]
      )
    }
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    y = NULL,
    x = "Tumours left unclassified by the reference methods",
    tag = "a"
  ) +
  theme_fig +
  theme(
    axis.text.y = element_text(size = 6),
    panel.grid.major.y = element_blank()
  )
panel_5a

# ============================================================
# FIGURE 5b
# ============================================================

pb_dat <- subset(
  fig5_dat,
  !is.na(Group)
)

pb_dat$Group <- factor(
  pb_dat$Group,
  levels = c(
    "Concordant",
    "Discordant",
    "Reference unassigned"
  )
)

panel_5b <- ggplot(
  pb_dat,
  aes(
    y = Group,
    x = MaxProb
  )
) +
  geom_violin(
    scale = "width",
    linewidth = 0.2,
    colour = "grey40",
    fill = "grey85"
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    linewidth = 0.2,
    fill = "white"
  ) +
  scale_fill_manual(
    values = c(
      Concordant = "grey85",
      Discordant = "grey85",
      `Reference unassigned` = "#0071B1"
    ),
    guide = "none"
  ) +
  scale_y_discrete(
    limits = rev(levels(pb_dat$Group))
  ) +
  scale_x_continuous(
    limits = c(0.25, 1),
    breaks = seq(0.25, 1, 0.25)
  ) +
  labs(
    y = NULL,
    x = "Posterior of the assigned class",
    tag = "b"
  ) +
  theme_fig +
  theme(
    axis.text.y = element_text(size = 6),
    panel.grid.major.y = element_blank()
  )
panel_5b

# ============================================================
# FIGURE 5c
# ============================================================

# Use existing calibration results where possible
if (!exists("cal") ||
    !is.data.frame(cal) ||
    !all(c("mean_p", "obs", "n", "lo", "hi") %in% names(cal))) {

  br <- cut(
    lab$MaxProb,
    breaks = c(0.25, 0.5, 0.6, 0.7, 0.8, 0.9, 1),
    include.lowest = TRUE
  )

  cal <- do.call(
    rbind,
    lapply(
      split(lab, br),
      function(d) {
        data.frame(
          mean_p = mean(d$MaxProb),
          obs = mean(d$Correct),
          n = nrow(d)
        )
      }
    )
  )

  cal <- cal[
    !is.na(cal$mean_p) & cal$n >= 10,
    ,
    drop = FALSE
  ]

  k <- round(cal$obs * cal$n)

  ci <- mapply(
    function(x, n) {
      binom.test(x, n)$conf.int * 100
    },
    k,
    cal$n
  )

  cal$lo <- ci[1, ]
  cal$hi <- ci[2, ]
}

rng <- range(
  c(
    cal$lo,
    cal$hi,
    100 * cal$mean_p
  )
) + c(-2, 2)

panel_5c <- ggplot(
  cal,
  aes(
    x = 100 * mean_p,
    y = 100 * obs
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3
  ) +
  geom_linerange(
    aes(
      ymin = lo,
      ymax = hi
    ),
    colour = "grey45",
    linewidth = 0.3
  ) +
  geom_line(
    linewidth = 0.4,
    colour = "grey30"
  ) +
  geom_point(
    aes(size = n),
    colour = "#2F3B45"
  ) +
  scale_size_area(
    max_size = 3,
    breaks = c(10, 100, 300, 600),
    name = "Tumours"
  ) +
  scale_x_continuous(
    labels = function(x) paste0(x, "%")
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x, "%")
  ) +
  coord_cartesian(
    xlim = rng,
    ylim = rng
  ) +
  labs(
    x = "Mean posterior of the assigned class",
    y = "Observed agreement with reference",
    tag = "c"
  ) +
  theme_fig +
  theme(
    aspect.ratio = 1,
    legend.position = "bottom",
    legend.key.size = grid::unit(3, "mm"),
    legend.title = element_blank(),
    legend.text = element_text(size = 5.5)
  )
panel_5c

# ============================================================
# FIGURE 5d
# ============================================================

TAU <- 0.70

# Reuse existing selective classification results
if (!exists("sel") ||
    !is.data.frame(sel) ||
    !all(c("tau", "coverage", "acc") %in% names(sel))) {

  taus <- seq(
    0.25,
    0.95,
    by = 0.01
  )

  sel <- do.call(
    rbind,
    lapply(taus, function(t) {

      k <- lab$MaxProb >= t

      data.frame(
        tau = t,
        coverage = 100 * mean(k),
        acc = if (sum(k) > 0) {
          100 * mean(lab$Correct[k])
        } else {
          NA_real_
        }
      )
    })
  )
}

# Load saved CMScaller predictions only if needed
if (!exists("cms_pred_list")) {
  cms_pred_list <- readRDS(
    out_path("cms_pred_list.rds")
  )
}

stopifnot(
  all(ord_ext %in% names(cms_pred_list))
)

# Calculate operating point from existing predictions
cms_pt <- do.call(
  rbind,
  lapply(ord_ext, function(k) {

    d <- subset(
      lab,
      Cohort == k
    )

    p <- cms_pred_list[[k]][d$Sample]

    data.frame(
      n = nrow(d),
      called = sum(!is.na(p)),
      right = sum(
        !is.na(p) &
        as.character(p) == as.character(d$Reference)
      )
    )
  })
)

cms_cov <- 100 *
  sum(cms_pt$called) /
  sum(cms_pt$n)

cms_acc <- 100 *
  sum(cms_pt$right) /
  sum(cms_pt$called)

cms_all <- cms_cov * cms_acc / 100

# Select the operating threshold robustly
tau_pt <- sel[
  which.min(abs(sel$tau - TAU)),
  ,
  drop = FALSE
]

panel_5d <- ggplot(
  sel,
  aes(
    x = coverage,
    y = acc
  )
) +
  geom_line(
    linewidth = 0.5,
    colour = "#2F3B45"
  ) +
  annotate(
    "segment",
    x = cms_cov,
    xend = 100,
    y = cms_acc,
    yend = cms_all,
    linetype = "dotted",
    colour = "grey55",
    linewidth = 0.3
  ) +
  annotate(
    "point",
    x = cms_cov,
    y = cms_acc,
    shape = 17,
    size = 1.8,
    colour = "grey45"
  ) +
  annotate(
    "point",
    x = 100,
    y = cms_all,
    shape = 2,
    size = 1.8,
    colour = "grey45"
  ) +
  annotate(
    "text",
    x = cms_cov,
    y = cms_acc,
    label = "CMScaller, called only",
    hjust = 1.1,
    vjust = -0.8,
    size = 2.2,
    colour = "grey30"
  ) +
  annotate(
    "text",
    x = 100,
    y = cms_all,
    label = "CMScaller, all labelled",
    hjust = 1.05,
    vjust = 1.8,
    size = 2.2,
    colour = "grey30"
  ) +
  geom_point(
    data = tau_pt,
    size = 1.8,
    colour = "#2F3B45"
  ) +
  annotate(
    "text",
    x = tau_pt$coverage,
    y = tau_pt$acc,
    label = sprintf("\u03c4 = %.2f", TAU),
    hjust = 0.55,
    vjust = 3.2,
    size = 2.2
  ) +
  scale_x_continuous(
    labels = function(x) paste0(x, "%")
  ) +
  scale_y_continuous(
    labels = function(x) paste0(x, "%")
  ) +
  labs(
    x = "Coverage (tumours assigned)",
    y = "Accuracy among assigned tumours",
    tag = "d"
  ) +
  theme_fig +
  theme(
    aspect.ratio = 1,
    panel.grid.minor = element_blank()
  )
panel_5d

# ASSEMBLY
fig5 <- (panel_5a | panel_5b) / (panel_5c | panel_5d) +
  plot_layout(heights = c(0.8, 1))
fig5 <- fig5 & theme(plot.margin = ggplot2::margin(2, 2, 2, 1))

fig5

save_figure(fig5, figure_path("Figure5"), width = 180, height = 180,
            dpi = 350, device = "tiff")

