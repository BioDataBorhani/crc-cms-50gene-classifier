# =============================================================================
# FIGURE 2 - signature selection
# =============================================================================
#
# a  Subtype Score landscape: between-subtype MAD against the median
#    within-subtype MAD, with the percentile bands marked
# b  cross-validated accuracy across the ten signature sizes
# c  first two principal components of the 50 selected genes
# d  z-scored expression of the 50 genes, split by reference subtype
#
# Reuses results computed by the analysis sections. No model is trained, no
# bootstrap is run and no statistical test is recomputed here.
#
# Requires : Sections 03, 04
# Produces : out/figures/Figure2.tiff
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "plot_theme.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "save_figure.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

# ---- Figure 2a: Subtype Score landscape ----
require_objects("pw_subtype_score_m", "Ensembl_list_Q97_m",
                "final_Ensembl_list_m", "comparison_table",
                "DF_for_subscore", "metadata_tumour",
                "df_importance_50", "sym_map",
                script = "analysis/04_model_training.R")

library(scales)
library(ggrepel)

thresholds <- c(0.90, 0.91, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99)

final_Ensembl_list_m <- list()

for (thr in thresholds) {
  n_genes <- ceiling(nrow(pw_subtype_score_m) * (1 - thr))

  final_Ensembl_list_m[[paste0("Q", thr * 100)]] <- pw_subtype_score_m %>%
    arrange(desc(SubtypeScore)) %>%
    slice_head(n = n_genes)
}

stopifnot(setequal(final_Ensembl_list_m$Q97$EnsemblID, Ensembl_list_Q97_m))

cut_scores <- sapply(final_Ensembl_list_m, function(d) min(d$SubtypeScore, na.rm = TRUE))
q97_score  <- cut_scores[["Q97"]]
print(round(cut_scores, 3))

band_lv <- c("< Q90", "Q90-Q95", "Q95-Q97", "Q97-Q99", "\u2265 Q99")

pw_subtype_score_m <- pw_subtype_score_m %>%
  mutate(Selected = EnsemblID %in% Ensembl_list_Q97_m, Band = cut(SubtypeScore,
    breaks = c(-Inf, cut_scores[["Q90"]], cut_scores[["Q95"]],
    cut_scores[["Q97"]], cut_scores[["Q99"]], Inf), labels = band_lv, right = FALSE))

print(cumsum(rev(table(pw_subtype_score_m$Band))))
print(sapply(final_Ensembl_list_m[c("Q99", "Q97", "Q95", "Q90")], nrow))

band_cols <- c("Q90-Q95"    = "#C2A5CF",   # light lavender
               "Q95-Q97"    = "#7570B3",   # slate purple
               "Q97-Q99"    = "#01665E",   # dark teal
               "\u2265 Q99" = "#000000")   # black

panel_2a <- ggplot(pw_subtype_score_m, aes(x = MedianMAD_within, y = MAD_between)) +
  geom_point(data = ~ filter(.x, Band == "< Q90"), colour = "grey85", size = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_abline(slope = 1, intercept = log10(q97_score), linetype = "dotted", linewidth = 0.3) +
  geom_point(data = ~ filter(.x, Band != "< Q90") %>% arrange(Band),
    aes(fill = Band), shape = 21, colour = "black", stroke = 0.15, size = 0.9) +
  scale_fill_manual(values = band_cols, drop = FALSE, breaks = rev(band_lv[-1]),
    name = "Subtype Score\npercentile") +
  scale_x_log10(breaks = c(0.3, 1, 3), labels = label_number()) +
  scale_y_log10(breaks = c(0.1, 0.3, 1, 3), labels = label_number()) +
  labs(x = "Within-subtype MAD (median; log scale)", y = "Between-subtype MAD (log scale)", tag = "a") +
  guides(fill = guide_legend(override.aes = list(size = 0.9)))+
  theme_fig +
  theme(legend.position = "none")

panel_2a

# ---- Figure 2b: accuracy across signature sizes ----
perf_df <- comparison_table %>%
  mutate(Threshold = factor(Threshold, levels = paste0("Q", 90:99))) %>%
  arrange(Threshold) %>%
  mutate(selected = Threshold == "Q97", x_lab = factor(paste0(Threshold, "\n", n_genes),
    levels = paste0(Threshold, "\n", n_genes)))

q97_x <- which(perf_df$selected)
q97_acc <- perf_df$Mean_Accuracy[q97_x] * 100
stopifnot(length(q97_x) == 1, q97_acc > 50)

panel_2b <- ggplot(perf_df, aes(x = x_lab, y = Mean_Accuracy * 100)) +
  annotate("rect", xmin = q97_x - 0.45, xmax = q97_x + 0.45,ymin = -Inf, ymax = Inf, fill = "grey90", colour = NA) +
  geom_hline(yintercept = q97_acc, linetype = "dotted", linewidth = 0.3, colour = "grey45") +
  geom_line(aes(group = 1), linewidth = 0.4, colour = "grey30") +
  geom_point(aes(colour = selected), size = 1.8) +
  scale_colour_manual(values = c(`FALSE` = "grey55", `TRUE` = "black"), guide = "none") +
  scale_y_continuous(labels = function(x) paste0(x, "%"), expand = expansion(mult = 0.08)) +
  labs(x = "Subtype Score percentile (genes)", y = "Cross-validated accuracy", tag = "b") +
  theme_fig +
  theme(axis.text.x = element_text(size = 5.5))

panel_2b

# ---- Figure 2c: principal components of the 50 genes ----
Test_EX_DF <- DF_for_subscore[rownames(DF_for_subscore) %in% Ensembl_list_Q97_m, ]
stopifnot(nrow(Test_EX_DF) == 50)

pca_res <- prcomp(t(Test_EX_DF), center = TRUE, scale. = TRUE)

flip <- sign(colSums(pca_res$rotation[, 1:2])); flip[flip == 0] <- 1
pca_res$x[, 1:2] <- sweep(pca_res$x[, 1:2, drop = FALSE], 2, flip, "*")
pca_res$rotation[, 1:2] <- sweep(pca_res$rotation[, 1:2, drop = FALSE], 2, flip, "*")

variance <- summary(pca_res)$importance[2, 1:2] * 100

pca_df_97 <- data.frame(pca_res$x[, 1:2]) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(metadata_tumour, by = "Sample")

stopifnot(nrow(pca_df_97) == 298, !anyNA(pca_df_97$Subtype))

panel_2c <- ggplot(pca_df_97, aes(PC1, PC2, colour = Subtype)) +
  geom_point(size = 0.9, alpha = 0.8) +
  stat_ellipse(aes(group = Subtype), type = "norm", level = 0.68, linewidth = 0.35, linetype = 2) +
  scale_colour_manual(values = cms_cols, guide = "none") +
  labs(x = paste0("PC1 (", round(variance[1], 1), "%)"),
    y = paste0("PC2 (", round(variance[2], 1), "%)"), tag = "c") +
  guides(fill = guide_legend(override.aes = list(size = 0.9))) +
  theme_fig +
  theme(legend.position = "none")

panel_2c

# ---- Figure 2d: expression heatmap ----
library(ComplexHeatmap); library(circlize); library(grid)

## data + checks
expr_50_mat    <- DF_for_subscore[rownames(DF_for_subscore) %in% Ensembl_list_Q97_m, ]
cms            <- metadata_tumour$Subtype[match(colnames(expr_50_mat), metadata_tumour$Sample)]
stopifnot(nrow(expr_50_mat) == 50, !anyNA(cms))
expr_50_scaled <- t(scale(t(expr_50_mat)))
rownames(expr_50_scaled) <- sym_map[rownames(expr_50_scaled)]

top_anno <- HeatmapAnnotation(
  `Reference CMS` = factor(cms, levels = names(cms_cols)),
  col = list(`Reference CMS` = cms_cols),
  simple_anno_size = unit(2, "mm"),
  show_annotation_name = FALSE,
  show_legend = FALSE)

ht <- Heatmap(expr_50_scaled, col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  top_annotation = top_anno, column_split = factor(cms, levels = names(cms_cols)),
  cluster_column_slices = FALSE, cluster_columns = TRUE, show_column_dend = FALSE,
  show_column_names = FALSE, column_title_gp = gpar(fontsize = 7, fontface = "bold", fontfamily = "Arial"),
  column_gap = unit(1.2, "mm"), cluster_rows = TRUE, show_row_dend = TRUE,
  row_dend_width = unit(5, "mm"), row_names_gp = gpar(fontsize = 5, fontface = "italic"),
  use_raster = FALSE, raster_quality = 5, heatmap_legend_param = list(
    title = "", labels_gp = gpar(fontsize = 5.5, fontfamily = "Arial"),
    legend_height = unit(20, "mm"), at = c(-2, -1, 0, 1, 2)))

panel_2d <- grid.grabExpr({
  ComplexHeatmap::draw(ht, show_heatmap_legend = FALSE,
    padding = unit(c(3,1,1,1), "mm"))
  grid.text("d", x = unit(1, "mm"), y = unit(1, "npc") - unit(1, "mm"),
    just = c("left", "top"), gp = gpar(fontsize = 10, fontface = "bold"))
}, width = 7.09, height = 4.9)

grid.newpage(); grid.draw(panel_2d)

# ---- Assemble and write ----
fig2 <- (panel_2a | panel_2b | panel_2c) /
        wrap_elements(full = panel_2d) +
  plot_layout(heights = c(1, 1.9))

save_figure(fig2, figure_path("Figure2"), width = 180, height = 190, dpi = 350, device = "tiff")

