# =============================================================================
# SECTION 03 - Subtype Score and the 50-gene signature
# =============================================================================
#
# Subtype Score = MAD across the four subtype means, divided by the median
# of the four within-subtype MADs. Genes are ranked by this score and the top
# ceiling(1638 * 0.03) = 50 are adopted (the Q97 cut).
# 
# Also fixes the published tumour order used by every later resampling step.
# 
# NOTE: the Notion export stored this entire section twice, in two formatting
# styles. The duplicate has been removed; the retained copy is the one with the
# stronger assertions, plus the save block from the second.
#
# -----------------------------------------------------------------------------
# Requires : Section 02
# Produces : normalised_matrix, DF_for_subscore, DF_long, sample_order,
#            pw_subtype_score_m, final_Ensembl_list_m, Ensembl_list_Q97_m, sig_map
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "sample_order.R"))


# Section 3.1
normalised_matrix <- as.data.frame(v_et$E) %>%
  tibble::rownames_to_column("EnsemblID") %>%
  mutate(EnsemblID = gsub("\\.\\d+$", "", EnsemblID)) %>%
  distinct(EnsemblID, .keep_all = TRUE) %>%
  tibble::column_to_rownames("EnsemblID")

# Section 3.2: Prepare expression data for subtype scoring

# Select the 1,638 candidate genes identified in Section 2.
DF_for_subscore <- normalised_matrix[
  rownames(normalised_matrix) %in% PW_DEA_ensembls, , drop = FALSE]

# Align tumour metadata with expression samples.
metadata_tumour <- metadata_tumour[
  colnames(DF_for_subscore), , drop = FALSE]

metadata_tumour$Sample <- rownames(metadata_tumour)

stopifnot(nrow(DF_for_subscore) == 1638,
  ncol(DF_for_subscore) == 298,
  identical(colnames(DF_for_subscore),
    metadata_tumour$Sample),
  !anyNA(metadata_tumour$Subtype))

# Section 3.3: Long-format expression data
DF_long <- DF_for_subscore %>%
  tibble::rownames_to_column("EnsemblID") %>%
  tidyr::pivot_longer(
    cols = -EnsemblID,
    names_to = "Sample",
    values_to = "Expression"
  ) %>%
  dplyr::left_join(
    metadata_tumour[, c("Sample", "Subtype")],
    by = "Sample"
  )

stopifnot(
  nrow(DF_long) == 1638 * 298,
  !anyNA(DF_long$Subtype),
  !anyNA(DF_long$Expression)
)

# The published tumour order, derived once here and reused by Sections 5-9.
# This is the column order of the filtered count matrix, i.e. the order in
# which samples entered voom(), NOT the column order of DF_for_subscore.
sample_order <- canonical_sample_order(a_CRC_normal_expected_counts_f,
                                       DF_for_subscore)

check_sample_order(factor(
  metadata_tumour$Subtype[match(sample_order, metadata_tumour$Sample)],
  levels = subtypes))

cat("First four samples:\n")
print(head(sample_order, 4))

# Recorded as a plain-text provenance artefact. Anything that loads a stored
# expression matrix and resamples by position must use this order.
writeLines(sample_order, table_path("sample_order_298.txt"))

# Calculate within-subtype MAD
pw_mad_within_m <- DF_long %>%
  dplyr::group_by(EnsemblID, Subtype) %>%
  dplyr::summarise(
    MAD_within = mad(Expression, na.rm = TRUE),
    .groups = "drop_last"
  ) %>%
  dplyr::summarise(
    MedianMAD_within = median(MAD_within, na.rm = TRUE),
    .groups = "drop"
  )

# Calculate between-subtype MAD
pw_mad_between_m <- DF_long %>%
  dplyr::group_by(EnsemblID, Subtype) %>%
  dplyr::summarise(
    mean_expr = mean(Expression, na.rm = TRUE),
    .groups = "drop_last"
  ) %>%
  dplyr::summarise(
    MAD_between = mad(mean_expr, na.rm = TRUE),
    .groups = "drop"
  )

# Calculate Subtype Score
pw_subtype_score_m <- dplyr::inner_join(
  pw_mad_within_m,
  pw_mad_between_m,
  by = "EnsemblID"
) %>%
  dplyr::mutate(
    SubtypeScore = MAD_between / MedianMAD_within
  ) %>%
  dplyr::filter(
    !is.na(SubtypeScore),
    SubtypeScore > 0,
    MedianMAD_within > 0,
    MAD_between > 0
  ) %>%
  dplyr::arrange(dplyr::desc(SubtypeScore))

stopifnot(nrow(pw_subtype_score_m) == 1638)

# Section 3.4
thresholds <- seq(0.90, 0.99, by = 0.01)

final_Ensembl_list_m <- setNames(
  lapply(thresholds, function(thr)
    pw_subtype_score_m %>%
      arrange(desc(SubtypeScore)) %>%
      slice_head(n = ceiling(nrow(pw_subtype_score_m) * (1 - thr)))),
  paste0("Q", thresholds * 100))

# Only the Q97 set is used downstream; the other nine thresholds are kept
# inside final_Ensembl_list_m and are swept in Section 6.14.
Ensembl_list_Q97_m <- final_Ensembl_list_m[[PRIMARY_THRESHOLD]]$EnsemblID

print(sapply(final_Ensembl_list_m, nrow))
stopifnot(identical(unname(sapply(final_Ensembl_list_m, nrow)),
                    c(164L, 148L, 132L, 115L, 99L, 82L, 66L, 50L, 33L, 17L)))

# Section 3.5
cut_scores <- sapply(final_Ensembl_list_m, function(d) min(d$SubtypeScore, na.rm = TRUE))
q97_score  <- cut_scores[["Q97"]]
print(round(cut_scores, 3))

band_lv <- c("< Q90", "Q90-Q95", "Q95-Q97", "Q97-Q99", "\u2265 Q99")

pw_subtype_score_m <- pw_subtype_score_m %>%
  mutate(Selected = EnsemblID %in% Ensembl_list_Q97_m,
         Band = cut(SubtypeScore,
                    breaks = c(-Inf, cut_scores[["Q90"]], cut_scores[["Q95"]],
                               cut_scores[["Q97"]], cut_scores[["Q99"]], Inf),
                    labels = band_lv, right = FALSE))

print(cumsum(rev(table(pw_subtype_score_m$Band))))

# Section 3.6
## Mean expression per gene per subtype, for the 50 selected genes only
subtype_means_50 <- DF_long %>%
  dplyr::filter(EnsemblID %in% Ensembl_list_Q97_m) %>%
  dplyr::group_by(EnsemblID, Subtype) %>%
  dplyr::summarise(
    mean_expr = mean(Expression, na.rm = TRUE),
    .groups = "drop"
  )

## Vote = subtype whose mean deviates most (absolutely) from the median of the
## four subtype means. Direction = sign of that deviation.
attribution_50 <- subtype_means_50 %>%
  group_by(EnsemblID) %>%
  mutate(med = median(mean_expr),
         dev = mean_expr - med) %>%
  slice_max(abs(dev), n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(EnsemblID,
            Vote      = as.character(Subtype),
            Direction = ifelse(dev > 0, "up", "down"))

## Symbols come from the candidate pool, which is already 1:1 with Ensembl IDs
sym_1638 <- PW_DEA_selected %>% distinct(EnsemblID, Gene)

sig_map <- attribution_50 %>%
  left_join(sym_1638, by = "EnsemblID") %>%
  left_join(pw_subtype_score_m[, c("EnsemblID", "SubtypeScore")], by = "EnsemblID") %>%
  arrange(Vote, desc(SubtypeScore)) %>%
  transmute(EnsemblID, Symbol = Gene, Vote, Direction,
            Module = NA_character_)        # filled in section 9

stopifnot(nrow(sig_map) == 50, !anyNA(sig_map$Symbol))
print(table(sig_map$Vote))
print(table(sig_map$Vote, sig_map$Direction))
print(subset(sig_map, Symbol == "RAB27B"))
# -----------------------------------------------------------------------------
# 3.7  Save
# -----------------------------------------------------------------------------
saveRDS(
  list(
    subtype_scores = pw_subtype_score_m,
    selected_genes = Ensembl_list_Q97_m,
    signature_map = sig_map
  ),
  out_path("section03_signature.rds")
)
