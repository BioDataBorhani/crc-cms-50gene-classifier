# =============================================================================
# tools/save_supplementary_inputs.R - inputs for the supplementary figures
# =============================================================================
#
# Run after Section 06. Figures S1 and S2 read these three files.
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))

require_objects("comparison_table", "ext_by_q", "d_all",
                script = "analysis/06_external_validation.R")

stopifnot(nrow(comparison_table) == 10L,
          nrow(ext_by_q) == 60L,
          nrow(d_all) == 1043L,
          all(c("Pctl2.5_Acc", "Pctl97.5_Acc") %in% names(comparison_table)))

saveRDS(comparison_table, out_path("comparison_table.rds"))
saveRDS(ext_by_q,         out_path("ext_by_q.rds"))
saveRDS(d_all,            out_path("external_predictions_all.rds"))

cat("Supplementary figure inputs written to", OUT_DIR, "\n")
