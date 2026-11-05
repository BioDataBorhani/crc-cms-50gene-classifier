# =============================================================================
# FIGURE 7 - survival
# =============================================================================
#
# a  per-gene, per-subtype hazard ratios from the pooled screen
# b  RAB27B in CMS2, by cohort and pooled
# c  Kaplan-Meier for the median split of RAB27B in CMS2
# d  detectable hazard ratios given the observed event counts
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Section 09
# Produces : out/figures/Figure7.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

# `subtypes` and `cms_cols` come from R/00_config.R and plot_theme.R.

HIT <- "RAB27B"
HIT_CMS <- "CMS2"

# Declared from the original power assessment
EVALUABLE <- c("CMS2", "CMS4")

# Load existing pooled survival data
if (!exists("sp") || !is.data.frame(sp)) {
  sp <- readRDS(out_path("pooled_survival_50genes.rds"))
}

# Load existing Cox regression results
if (!exists("fit1") || !is.data.frame(fit1)) {
  fit1 <- readRDS(out_path("pooled_subtype_gene_cox.rds"))
}

# Check required objects
stopifnot(
  is.data.frame(sp),
  is.data.frame(fit1),
  all(c("Sample", "Cohort", "Subtype", "time", "event", HIT) %in% names(sp)),
  all(c("Subtype", "Gene", "HR", "L", "U", "P", "FDR") %in% names(fit1)),
  exists("cms_cols"),
  exists("theme_fig")
)

# Preserve original factor levels
sp$Subtype <- factor(
  as.character(sp$Subtype),
  levels = subtypes
)

sp$Cohort <- factor(
  as.character(sp$Cohort),
  levels = c("GSE39582", "KAP230608", "TCGA")
)

fit1$Subtype <- factor(
  as.character(fit1$Subtype),
  levels = subtypes
)

# ============================================================
# FIGURE 7a - Cox regression results
# ============================================================

fit1$Eval <- ifelse(
  as.character(fit1$Subtype) %in% EVALUABLE,
  "Evaluable",
  "Underpowered"
)

fit1$Survivor <- fit1$FDR < 0.05

# Benjamini-Hochberg significance threshold
p_sorted <- sort(fit1$P)

bh_candidates <- p_sorted[
  p_sorted <= seq_along(p_sorted) * 0.05 / nrow(fit1)
]

bh_cut <- if (length(bh_candidates)) {
  max(bh_candidates)
} else {
  NA_real_
}

# Preserve original plot
panel_7a <- ggplot(
  fit1,
  aes(x = HR, y = -log10(P))
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3
  ) +
  geom_hline(
    yintercept = -log10(bh_cut),
    linetype = "dotted",
    colour = "grey35",
    linewidth = 0.3
  ) +
  geom_point(
    aes(colour = Subtype, shape = Eval),
    size = 1,
    alpha = 0.8
  ) +
  geom_text(
    data = subset(fit1, Survivor),
    aes(label = Gene),
    hjust = -0.2,
    vjust = 0.4,
    size = 2.1,
    colour = "grey15"
  ) +
  annotate(
    "text",
    x = Inf,
    y = -log10(bh_cut),
    label = "FDR 0.05",
    hjust = 1.05,
    vjust = 1.6,
    size = 1.9,
    colour = "grey35"
  ) +
  scale_x_continuous(
    transform = "log2",
    breaks = c(0.5, 0.7, 1, 1.4, 2, 3)
  ) +
  scale_colour_manual(
    values = cms_cols,
    name = NULL
  ) +
  scale_shape_manual(
    values = c(
      Evaluable = 16,
      Underpowered = 1
    ),
    name = NULL
  ) +
  labs(
    x = "Hazard ratio per standard deviation",
    y = expression(-log[10] ~ italic(P)),
    tag = "a"
  ) +
  theme_fig +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 6)
  )

panel_7a

# ============================================================
# FIGURE 7b - RAB27B hazard ratios
# ============================================================

# Extract the relevant existing survival data
dh <- subset(
  sp,
  Subtype == HIT_CMS
)

dh$x <- dh[[HIT]]
dh$Cohort <- droplevels(dh$Cohort)

# Reuse existing summary where available
if (!exists("fb") ||
    !is.data.frame(fb) ||
    !all(c("Group", "events", "HR", "L", "U", "P") %in% names(fb))) {

  one <- function(d, label) {

    f <- if (nlevels(droplevels(d$Cohort)) > 1) {

      coxph(
        Surv(time, event) ~ x + strata(Cohort),
        data = d
      )

    } else {

      coxph(
        Surv(time, event) ~ x,
        data = d
      )
    }

    s <- summary(f)

    data.frame(
      Group = label,
      events = s$nevent,
      HR = s$conf.int[1, 1],
      L = s$conf.int[1, 3],
      U = s$conf.int[1, 4],
      P = s$coefficients[1, 5]
    )
  }

  fb <- rbind(
    one(dh, "Pooled, three cohorts"),
    one(
      subset(dh, Cohort != "KAP230608"),
      "Pooled, excluding KAP230608"
    ),
    do.call(
      rbind,
      lapply(
        levels(dh$Cohort),
        function(k) {
          one(
            subset(dh, Cohort == k),
            k
          )
        }
      )
    )
  )
}

# Format labels without duplicating event counts
fb$Group <- as.character(fb$Group)

fb$Group <- factor(
  fb$Group,
  levels = rev(unique(fb$Group))
)

fb$Pooled <- grepl(
  "^Pooled",
  as.character(fb$Group)
)

panel_7b <- ggplot(
  fb,
  aes(x = HR, y = Group)
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.3
  ) +
  geom_errorbar(
    aes(xmin = L, xmax = U),
    orientation = "y",
    width = 0.18,
    linewidth = 0.35,
    colour = "grey40"
  ) +
  geom_point(
    aes(size = events, shape = Pooled),
    colour = "#0071B1"
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%.2f (%.2f\u2013%.2f)",
        HR, L, U
      )
    ),
    x = 1.15,
    hjust = 0,
    size = 1.8,
    colour = "grey20"
  ) +
  scale_x_continuous(
    transform = "log2",
    breaks = c(0.1, 0.25, 0.5, 1)
  ) +
  coord_cartesian(
    xlim = c(0.08, 5)
  ) +
  scale_shape_manual(
    values = c(
      `TRUE` = 18,
      `FALSE` = 16
    ),
    guide = "none"
  ) +
  scale_size_area(
    max_size = 3,
    name = "Deaths"
  ) +
  labs(
    x = paste(
      HIT,
      "hazard ratio per SD, within",
      HIT_CMS
    ),
    y = NULL,
    tag = "b"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text = element_text(size = 6),
    legend.position = "right",
    legend.key.size = grid::unit(3, "mm"),
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 5.5)
  )

panel_7b

# ============================================================
# FIGURE 7c - Kaplan-Meier survival curves
# ============================================================

# Median split within each cohort
dh$grp <- factor(
  ifelse(
    dh$x > ave(
      dh$x,
      dh$Cohort,
      FUN = median
    ),
    "High",
    "Low"
  ),
  levels = c("Low", "High")
)

# Reuse existing KM data where possible
if (!exists("km") ||
    !is.data.frame(km) ||
    !all(c("time", "surv", "grp") %in% names(km))) {

  sf <- survfit(
    Surv(time, event) ~ grp,
    data = dh
  )

  km <- data.frame(
    time = sf$time,
    surv = sf$surv,
    grp = rep(
      sub(".*=", "", names(sf$strata)),
      sf$strata
    )
  )

  km <- rbind(
    data.frame(
      time = 0,
      surv = 1,
      grp = unique(km$grp)
    ),
    km
  )
}

km$grp <- factor(
  as.character(km$grp),
  levels = c("Low", "High")
)

panel_7c <- ggplot(
  km,
  aes(
    x = time,
    y = 100 * surv,
    colour = grp
  )
) +
  geom_step(
    linewidth = 0.5
  ) +
  scale_colour_manual(
    values = c(
      Low = "black",
      High = "#0071B1"
    ),
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = seq(0, 150, 30)
  ) +
  coord_cartesian(
    xlim = c(0, 120),
    ylim = c(0, 100)
  ) +
  labs(
    x = "Months",
    y = "Overall survival (%)",
    tag = "c"
  ) +
  theme_fig +
  theme(
    axis.text = element_text(size = 6)
  )
panel_7c

# ============================================================
# FIGURE 7d - Statistical power
# ============================================================

ev <- tapply(
  sp$event,
  list(sp$Subtype, sp$Cohort),
  function(x) sum(x == 1)
)

ev[is.na(ev)] <- 0

pw <- data.frame(
  Subtype = factor(
    subtypes,
    levels = rev(subtypes)
  ),
  events = rowSums(ev)[subtypes]
)

pw$detectable <- exp(
  (1.96 + 0.8416) / sqrt(pw$events)
)

pw$Eval <- ifelse(
  as.character(pw$Subtype) %in% EVALUABLE,
  "Evaluable",
  "Underpowered"
)

panel_7d <- ggplot(
  pw,
  aes(
    x = detectable,
    y = Subtype
  )
) +
  geom_vline(
    xintercept = 2,
    linetype = "dotted",
    colour = "grey35",
    linewidth = 0.3
  ) +
  geom_segment(
    aes(
      x = 1,
      xend = detectable,
      yend = Subtype
    ),
    colour = "grey75",
    linewidth = 0.4
  ) +
  geom_point(
    aes(
      colour = Subtype,
      shape = Eval
    ),
    size = 2
  ) +
  geom_text(
    aes(
      label = sprintf(
        "%d deaths",
        events
      )
    ),
    hjust = -0.3,
    size = 1.9,
    colour = "grey25"
  ) +
  scale_colour_manual(
    values = cms_cols,
    guide = "none"
  ) +
  scale_shape_manual(
    values = c(
      Evaluable = 16,
      Underpowered = 1
    ),
    name = NULL
  ) +
  scale_x_continuous(
    expand = expansion(
      mult = c(0.02, 0.28)
    )
  ) +
  labs(
    x = "Smallest hazard ratio detectable at 80% power",
    y = NULL,
    tag = "d"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text = element_text(size = 6),
    legend.position = "none"
  )

panel_7d

# ASSEMBLY
top <- panel_7a | panel_7b
down <- (panel_7c | panel_7d) +
  plot_layout(width = c(1, 1.1))
  
fig7 <- top/ down +
  plot_layout(heights = c(1, 1.2))

fig7

fig7 <- fig7 & theme(plot.margin = ggplot2::margin(2, 2, 2, 1))

fig7

save_figure(fig7, figure_path("Figure7"), width = 180, height = 180,
            dpi = 350, device = "tiff")
