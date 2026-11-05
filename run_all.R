# =============================================================================
# run_all.R - run the whole pipeline in order
# =============================================================================
#
#   Rscript run_all.R                 everything
#   Rscript run_all.R 05 06 07        those sections only
#   Rscript run_all.R figures         the figure scripts only
#   Rscript run_all.R --from 05       section 05 onwards, then the figures
#
# Each step runs in the global environment, because the sections pass objects
# to one another rather than writing everything to disk. A console transcript
# of every step is written to out/logs/.
#
# Sections 02, 04, 05 and 06 are the expensive ones: 04 fits 10,000 models and
# 05 fits roughly 5,500, so a full run takes hours rather than minutes.
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))

ANALYSIS <- c(
  "01_setup_and_inputs",
  "02_differential_expression",
  "03_feature_selection",
  "04_model_training",
  "05_internal_benchmarks",
  "06_external_validation",
  "07_confidence_and_clinical",
  "08_wgcna",
  "09_survival"
)

FIGURES <- c("figure_2", "figure_3", "figure_4", "figure_5",
             "figure_6", "figure_7", "figure_s1", "figure_s2")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) >= 2L && args[1] == "--from") {
  i <- grep(paste0("^", args[2]), ANALYSIS)
  if (!length(i)) stop("No section matches '", args[2], "'", call. = FALSE)
  steps <- c(file.path("analysis", ANALYSIS[seq(min(i), length(ANALYSIS))]),
             file.path("figures", FIGURES))
} else if (length(args) == 1L && args == "figures") {
  steps <- file.path("figures", FIGURES)
} else if (length(args)) {
  sel <- unlist(lapply(args, function(a) {
    j <- grep(paste0("^", a), c(ANALYSIS, FIGURES))
    if (!length(j)) stop("No script matches '", a, "'", call. = FALSE)
    c(ANALYSIS, FIGURES)[j]
  }))
  steps <- ifelse(sel %in% ANALYSIS,
                  file.path("analysis", sel), file.path("figures", sel))
} else {
  steps <- c(file.path("analysis", ANALYSIS), file.path("figures", FIGURES))
}

cat(strrep("=", 78), "\n")
cat("CRC 50-gene CMS classifier - pipeline\n")
cat("root : ", PROJECT_ROOT, "\n", sep = "")
cat("steps: ", length(steps), "\n", sep = "")
cat(strrep("=", 78), "\n")

timings <- data.frame(step = character(), minutes = numeric(),
                      status = character(), stringsAsFactors = FALSE)

for (s in steps) {
  script <- file.path(PROJECT_ROOT, paste0(s, ".R"))
  stopifnot(file.exists(script))

  cat("\n", strrep("-", 78), "\n", sep = "")
  cat("RUN  ", s, "   (", format(Sys.time(), "%H:%M:%S"), ")\n", sep = "")
  cat(strrep("-", 78), "\n", sep = "")

  t0  <- Sys.time()
  log <- log_path(paste0(gsub("/", "_", s), ".log"))

  res <- try({
    con <- file(log, open = "wt")
    sink(con, split = TRUE)
    sink(con, type = "message")
    on.exit({ sink(type = "message"); sink(); close(con) }, add = TRUE)
    source(script, echo = FALSE, local = FALSE)
    sink(type = "message"); sink(); close(con)
    on.exit()
    TRUE
  }, silent = FALSE)

  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ok   <- !inherits(res, "try-error")

  timings <- rbind(timings, data.frame(step = s, minutes = round(mins, 2),
                                       status = if (ok) "ok" else "FAILED",
                                       stringsAsFactors = FALSE))

  cat(sprintf("\n%s  %s in %.1f min   (log: %s)\n",
              if (ok) "DONE" else "FAILED", s, mins, basename(log)))

  if (!ok) {
    cat("\nStopping. See the log above for the error.\n")
    print(timings, row.names = FALSE)
    stop("Pipeline failed at ", s, call. = FALSE)
  }
}

cat("\n", strrep("=", 78), "\n", sep = "")
print(timings, row.names = FALSE)
cat(sprintf("\nTotal: %.1f min\n", sum(timings$minutes)))
cat("Outputs in ", OUT_DIR, "\n", sep = "")
cat(strrep("=", 78), "\n")

writeLines(capture.output(sessionInfo()), log_path("sessionInfo.txt"))
write.csv(timings, log_path("timings.csv"), row.names = FALSE)
