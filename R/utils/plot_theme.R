# =============================================================================
# R/utils/plot_theme.R - shared visual settings for manuscript figures
# =============================================================================
#
# The single definition of cms_cols and theme_fig. figures/figure_2.R used to
# carry a second copy; both are identical and the duplicate has been removed.
# =============================================================================

# Attached here as well as in R/00_packages.R, because figure_s1.R and
# figure_s2.R source this file on its own when theme_fig is not in scope.
library(ggplot2)

cms_cols <- c(
  CMS1 = "#E79F24", CMS2 = "#0071B1",
  CMS3 = "#CA78A6", CMS4 = "#009E74"
)

theme_fig <- theme_bw(base_size = 7) +
  theme(
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
    panel.grid.major = element_blank(),
    axis.line = element_blank(),
    plot.tag = element_text(size = 10, face = "bold"),
    axis.title = element_text(size = 7)
  )
