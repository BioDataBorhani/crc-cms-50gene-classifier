# =============================================================================
# R/utils/save_figure.R - write a manuscript figure at journal specification
# =============================================================================
#
# Previously defined inside figures/figure_2.R while figures 3-7, S1 and S2
# all called it, so those scripts only worked if figure_2.R had been run first
# in the same session. The function body is unchanged.
#
# Genomics, Proteomics & Bioinformatics requires TIFF, JPEG or EPS at 350 dpi
# (line art 600 dpi), sized in millimetres.
# =============================================================================

save_figure <- function(plot, path, width, height, dpi = 350,
                        device = c("tiff", "jpeg", "eps")) {
  device <- match.arg(device)
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  f <- paste0(path, ".", device)

  args <- list(filename = f, plot = plot, width = width, height = height,
               units = "mm", dpi = dpi, bg = "white", limitsize = FALSE)
  if (device == "tiff") args$compression <- "lzw"
  if (device == "jpeg") args$quality     <- 100

  do.call(ggplot2::ggsave, args)
  message(sprintf("%s  |  %.0f x %.0f mm @ %d dpi  (%.1f MB)",
                  f, width, height, dpi, file.size(f) / 1024^2))
  invisible(f)
}
