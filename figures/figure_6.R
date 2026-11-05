# =============================================================================
# FIGURE 6 - WGCNA modules and biological interpretation
# =============================================================================
#
# a  module-subtype eigengene correlations
# b  signature-gene enrichment across modules
# c  signature-gene subtype votes by module
# d  GO biological-process enrichment per module
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Section 08
# Produces : out/figures/Figure6.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

# `subtypes` and `cms_cols` come from R/00_config.R and plot_theme.R.

HEAT_LOW  <- "#2166AC"
HEAT_MID  <- "#F7F7F7"
HEAT_HIGH <- "#B2182B"

# Load saved Figure 6 inputs, if available
if (file.exists(out_path("Figure6_inputs.rds"))) {
  fig6_inputs <- readRDS(out_path("Figure6_inputs.rds"))
}

# Restore missing objects from saved Figure 6 inputs
restore_fig6 <- function(name) {
  if (!exists(name, envir = .GlobalEnv, inherits = FALSE) &&
      exists("fig6_inputs") &&
      name %in% names(fig6_inputs)) {
    assign(name, fig6_inputs[[name]], envir = .GlobalEnv)
  }
}

for (nm in c(
  "mods", "sizes", "ME", "R", "P",
  "enrich", "sig_map", "vote_tab"
)) {
  restore_fig6(nm)
}

# Load saved gene-module assignments only if needed
if (!exists("mod")) {
  mod <- read.csv(
    data_path("WGCNA_gene_module_assignments.csv"),
    stringsAsFactors = FALSE
  )
}

# Load saved gene significance / module membership
# only if required
if (!exists("gsmm")) {
  gsmm <- read.csv(
    table_path("WGCNA_gene_module_GS_MM.csv"),
    stringsAsFactors = FALSE
  )
}

# Recover module ordering from existing results if missing
if (!exists("mods")) {
  mods <- setdiff(
    names(gsmm)[-(1:2)],
    c("Unassigned", paste0("GS.", subtypes))
  )
}

if (!exists("sizes")) {
  sizes <- table(mod$Module)[mods]
}

# Check essential objects
required <- c(
  "mods", "sizes", "R", "P",
  "enrich", "sig_map", "theme_fig", "cms_cols"
)

require_objects(required, script = "analysis/08_wgcna.R")
# ============================================================
# FIGURE 6a - Module-CMS correlations
# ============================================================

d_a <- data.frame(
  Module = rep(mods, times = 4),
  CMS = rep(subtypes, each = length(mods)),
  r = as.vector(R),
  p = as.vector(P)
)

lv <- sprintf(
  "%s (%d)",
  mods,
  sizes[mods]
)

d_a$Module <- factor(
  sprintf(
    "%s (%d)",
    d_a$Module,
    sizes[d_a$Module]
  ),
  levels = rev(lv)
)

d_a$star <- as.character(
  cut(
    d_a$p,
    c(-Inf, .001, .01, .05, Inf),
    labels = c("***", "**", "*", "")
  )
)

fmt_p <- function(p) {
  ifelse(
    p < 0.001,
    "(< 0.001)",
    sprintf("(%.3f)", p)
  )
}

d_a$lab <- sprintf(
  "%.2f\n%s",
  d_a$r,
  fmt_p(d_a$p)
)

panel_6a <- ggplot(
  d_a,
  aes(x = CMS, y = Module, fill = r)
) +
  geom_tile(
    colour = "white",
    linewidth = 0.4
  ) +
  geom_text(
    aes(
      label = lab,
      colour = abs(r) > 0.55
    ),
    size = 2.4,
    lineheight = 0.95,
    show.legend = FALSE
  ) +
  scale_fill_gradient2(
    low = HEAT_LOW,
    mid = HEAT_MID,
    high = HEAT_HIGH,
    midpoint = 0,
    limits = c(-0.8, 0.8),
    name = "Correlation"
  ) +
  scale_colour_manual(
    values = c(
      "FALSE" = "grey15",
      "TRUE" = "white"
    )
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
  theme_fig +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(
      size = 6,
      face = "bold"
    ),
    legend.position = "none"
  )
# ============================================================
# FIGURE 6b - Signature genes per module
# ============================================================

d_b <- enrich

d_b$Module <- factor(
  d_b$Module,
  levels = c(
    "Unassigned",
    rev(mods)
  )
)

d_b$lab <- ifelse(
  !is.na(d_b$FDR) & d_b$FDR < 0.05,
  sprintf("FDR %.3g", d_b$FDR),
  ""
)

panel_6b <- ggplot(
  d_b,
  aes(y = Module)
) +
  geom_segment(
    aes(
      x = Expected,
      xend = N_sig,
      yend = Module
    ),
    colour = "grey70",
    linewidth = 0.4
  ) +
  geom_point(
    aes(x = Expected),
    shape = 124,
    size = 2.6,
    colour = "grey55"
  ) +
  geom_point(
    aes(
      x = N_sig,
      shape = is.na(FDR)
    ),
    size = 2.2,
    colour = "#2F3B45"
  ) +
  geom_text(
    aes(
      x = N_sig,
      label = lab
    ),
    vjust = -1.5,
    size = 1.9,
    colour = "grey25"
  ) +
  scale_x_continuous(
    breaks = seq(0, 25, 5),
    expand = expansion(
      mult = c(0.02, 0.18)
    )
  ) +
  coord_cartesian(
    xlim = c(
      0,
      max(26, max(d_b$N_sig) + 4)
    )
  ) +
  labs(
    x = "Signature genes (| = expected)",
    y = NULL,
    tag = "b"
  ) +
  scale_shape_manual(
    values = c(
      `FALSE` = 16,
      `TRUE` = 1
    ),
    guide = "none"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text = element_text(size = 6)
  )

panel_6b

# ============================================================
# FIGURE 6c - Signature gene votes
# ============================================================

if (!exists("vote_tab")) {

  vote_tab <- table(
    Module = factor(
      sig_map$Module,
      levels = c(
        mods,
        "Unassigned",
        "Not in network"
      )
    ),
    Votes = factor(
      sig_map$Vote,
      levels = subtypes
    )
  )
}

d_c <- as.data.frame(vote_tab)

names(d_c) <- c(
  "Module",
  "Votes",
  "n"
)

d_c <- subset(
  d_c,
  n > 0
)

d_c$Module <- factor(
  as.character(d_c$Module),
  levels = c(
    "Not in network",
    "Unassigned",
    rev(mods)
  )
)

stopifnot(!anyNA(d_c$Module))

d_c$big <- d_c$n >= 5

panel_6c <- ggplot(
  d_c,
  aes(
    x = Votes,
    y = Module
  )
) +
  geom_hline(
    yintercept = 2.5,
    colour = "grey80",
    linewidth = 0.3
  ) +
  geom_point(
    aes(
      size = n,
      colour = Votes
    )
  ) +
  geom_text(
    data = subset(d_c, big),
    aes(label = n),
    size = 2,
    colour = "white",
    fontface = "bold"
  ) +
  geom_text(
    data = subset(d_c, !big),
    aes(label = n),
    size = 2,
    colour = "grey25",
    hjust = -0.9
  ) +
  scale_colour_manual(
    values = cms_cols,
    guide = "none"
  ) +
  scale_size_area(
    max_size = 4.5,
    guide = "none"
  ) +
  scale_x_discrete(
    position = "top",
    expand = expansion(add = 0.7)
  ) +
  labs(
    x = "Subtype the gene votes for",
    y = NULL,
    tag = "c"
  ) +
  theme_fig +
  theme(
    panel.grid.major = element_line(
      linewidth = 0.2,
      colour = "grey88"
    ),
    panel.grid.minor = element_blank(),
    axis.text = element_text(
      size = 6,
      face = "bold"
    )
  )

panel_6c

# ============================================================
# FIGURE 6d - GO biological processes
# ============================================================

GO_CACHE <- out_path("go_simplified_6modules.rds")

# Load existing GO results only
if (!exists("go_simp")) {

  if (!file.exists(GO_CACHE)) {
    stop(
      "GO results are missing. ",
      "Expected file: ", GO_CACHE
    )
  }

  go_simp <- readRDS(GO_CACHE)
}

# Original exclusion
drop_terms <- c(
  "binding of sperm to zona pellucida"
)

ratio_num <- function(x) {
  vapply(
    strsplit(as.character(x), "/"),
    function(z) {
      as.numeric(z[1]) / as.numeric(z[2])
    },
    numeric(1)
  )
}

mods_go <- mods[
  !vapply(
    go_simp[mods],
    is.null,
    logical(1)
  )
]

TOP_N <- 5

# Reuse saved enrichment results
# Only prepare the plotting table
d_d <- do.call(
  rbind,
  lapply(mods_go, function(m) {

    r <- as.data.frame(go_simp[[m]])

    r <- r[
      r$p.adjust < 0.05 &
        !r$Description %in% drop_terms,
    ]

    if (!nrow(r)) {
      return(NULL)
    }

    r <- r[
      order(r$p.adjust),
    ][
      seq_len(min(TOP_N, nrow(r))),
    ]

    data.frame(
      Module = m,
      Term = r$Description,
      Count = r$Count,
      FE = ratio_num(r$GeneRatio) /
        ratio_num(r$BgRatio),
      FDR = r$p.adjust,
      row.names = NULL
    )
  })
)

stopifnot(
  !is.null(d_d),
  nrow(d_d) > 0
)

d_d$Module <- factor(
  d_d$Module,
  levels = mods_go
)

d_d <- d_d[
  order(d_d$Module, d_d$FE),
]

wrap_lab <- function(x, n = 34) {
  vapply(
    x,
    function(s) {
      paste(
        strwrap(s, width = n),
        collapse = "\n"
      )
    },
    character(1),
    USE.NAMES = FALSE
  )
}

# Preserve unique module-term identifiers
d_d$key <- factor(
  paste(
    d_d$Module,
    d_d$Term,
    sep = "||"
  ),
  levels = unique(
    paste(
      d_d$Module,
      d_d$Term,
      sep = "||"
    )
  )
)

panel_6d <- ggplot(
  d_d,
  aes(
    x = FE,
    y = key
  )
) +
  geom_segment(
    aes(
      x = 1,
      xend = FE,
      yend = key
    ),
    colour = "grey80",
    linewidth = 0.3
  ) +
  geom_point(
    aes(
      size = Count,
      fill = -log10(FDR)
    ),
    shape = 21,
    colour = "grey30",
    stroke = 0.25
  ) +
  facet_grid(
    Module ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_y_discrete(
    labels = function(k) {
      wrap_lab(
        sub(".*\\|\\|", "", k)
      )
    }
  ) +
  scale_fill_gradient(
    low = "grey88",
    high = "#2F3B45",
    limits = c(0, 30),
    oob = scales::squish,
    name = NULL
  ) +
  scale_size_area(
    max_size = 3.5,
    breaks = c(5, 50, 100, 190),
    name = NULL
  ) +
  scale_x_continuous(
    trans = "log2",
    breaks = c(1, 2, 5, 10, 20, 40),
    expand = expansion(
      mult = c(0, 0.08)
    )
  ) +
  coord_cartesian(
    xlim = c(1, NA)
  ) +
  labs(
    x = "Fold enrichment",
    y = NULL,
    tag = "d"
  ) +
  theme_fig +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(
      size = 5.2,
      lineheight = 0.85
    ),
    axis.text.x = element_text(size = 6),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(
      angle = 0,
      size = 7,
      face = "bold"
    ),
    legend.position = "right",
    legend.key.size = grid::unit(2, "mm"),
    legend.title = element_blank(),
    legend.text = element_text(size = 4.5),
    legend.box = "vertical"
  )

panel_6d

top <- panel_6a | panel_6c
down <- (panel_6b | panel_6d) +
  plot_layout(width = c(1, 1.1))
  
fig6 <- top/ down +
  plot_layout(heights = c(1, 1.2))

fig6

fig6 <- fig6 & theme(plot.margin = ggplot2::margin(2, 2, 2, 1))

fig6

save_figure(fig6, figure_path("Figure6"), width = 180, height = 180,
            dpi = 350, device = "tiff")

