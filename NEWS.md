# Changelog

## 1.0.0 (2026-11-05) - first reviewable release

Reorganisation of the analysis scripts into a self-contained repository. No
analysis was altered except the one item in `DISCREPANCIES.md` section A, where
the stored code disagreed with the published Table S4.

### Structure

- Research-compendium layout. `R/` holds only code that is sourced by
  something else -- `00_config.R`, `00_packages.R` and `utils/`. Anything
  executed as a step in its own right lives at the top level, in `analysis/`
  (01..09), `figures/`, `tools/` or `data-raw/`, so a library and a stage of
  the pipeline are distinguishable from the directory alone.
- `R/00_config.R` holds the project root, every output location and the shared
  constants. Nothing calls `setwd()` and no path is machine-specific.
- `R/00_packages.R` declares every dependency once and stops with the list of
  anything missing.
- Five output conventions (`out/`, `results/`, `results/intermediate/`,
  `results/models/`, `results/CV/`, plus two figure directories) replaced by
  path helpers used on both sides of every save/load pair.
- `data-raw/manifest.csv` documents every input with source, accession, landing
  page and expected dimensions. `data-raw/verify_inputs.R` records and
  checks SHA-256 for each.
- `run_all.R` runs the pipeline in order with per-step logs and timings.
- `tools/check_repository.R` performs six static checks over the whole
  repository with no data: parse, ASCII-only source, no machine-specific paths,
  a closed save/load graph, no duplicated blocks, and shared constants defined
  once.

### Corrected

- Section 5.7: the deployed MLR arm was being tuned over five decay values and
  the tuned arm was capped at decay = 1, so it collapsed onto the deployed
  model and reported a tuning gain of 0 pp. Restored to decay = 1 and
  `10^seq(-3, 1, length.out = 5)` respectively, which reproduces the published
  90.716% and 91.496%.
- Section 6.14 referenced `metadata_c_f_tumour`, which no script defines.
- Section 8 opened with `wgcna_expr <- expr` before `expr` existed, and used
  `mod` without creating it. Both now read the stored network from `Data/`.
- Section 8 wrote a derived copy of its own input back into `Data/`. Removed.
- Four files were read by figure scripts and written by no script.
- `figure_2.R` and `06_external_validation.R` did not parse.
- `save_figure()` and `sym_map` lived in `figure_2.R` while five other figures
  needed them, so those figures only worked if `figure_2.R` had been run first.
- The check that the Q90-Q99 threshold sweep rests on was a `print()` and could
  not fail a run. Now an assertion.
- `export_model.R` read from a directory no script wrote to.
- `figure_5.R` built a guard and never checked it.

### Removed

Wholesale duplication: sections 03, 05, 06 and 08 each stored the entire
analysis twice, and Section 6.20 twice within each copy of section 06.
Expression counts fell from 62 to 38, 305 to 153, 450 to 219 and 254 to 131.
`make_ref_array()` in Section 7 duplicated Section 6.5A with weaker
assertions. `figure_4.R` carried an unreachable second copy of its sensitivity
block. `cms_cols` and `theme_fig` were defined twice.

### Added

- `R/utils/sample_order.R`: the published tumour order, derived once, with a
  fingerprint assertion. The bootstraps resample by position, so this is part
  of the analysis specification rather than a storage detail.
- Saves for everything a figure reads: Section 8.13 writes `Figure6_inputs.rds`,
  Section 9.9 writes the pooled survival objects, Section 4.9 writes
  `comparison_table`, `sym_map` and the per-threshold results.
