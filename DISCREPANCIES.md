# Discrepancies found while packaging

Every defect found in the supplied scripts, and what was done about it.

Two categories are kept apart deliberately:

- **A. Would have changed a published number.** One item. Fixed, because the
  stored code disagreed with Table S4.
- **B. Would have stopped the pipeline, or was dead weight.** Everything else.
  Fixed without touching any computation.

Nothing was adjusted to force agreement with the manuscript. Where the stored
code and the published numbers disagreed, the disagreement is described and the
reasoning for the resolution is given.

---

## A. Changes a published number

### 1. The deployed and tuned MLR arms had the wrong decay grids

`analysis/05_internal_benchmarks.R`, Section 5.7.

As stored, in **both** copies of the section:

```r
m_mlr       <- train(..., tuneGrid = data.frame(decay = 10^seq(-3, 1, length.out = 5)))
m_mlr_tuned <- train(..., tuneGrid = data.frame(decay = c(0.001, 0.01, 0.1, 0.5, 1)))
```

`m_mlr` is "MLR, decay = 1 (deployed)" in Table S4 and must be a single decay
value, 1, as selected in Section 4.5. `m_mlr_tuned` is "MLR, penalty tuned" and
needs a grid that reaches 10.

As stored, the deployed arm was itself tuned, and the tuned arm could not exceed
decay = 1, so it collapsed onto the deployed model. `tuning_comparison` then
reports a gain of 0 pp and `summary(diff(res2))` returns `NA` for that contrast.

Restored to:

```r
m_mlr       <- train(..., tuneGrid = data.frame(decay = DECAY_PARAM))
m_mlr_tuned <- train(..., tuneGrid = data.frame(decay = 10^seq(-3, 1, length.out = 5)))
```

Published values this reproduces: deployed **90.716%**, tuned **91.496%**,
tuning gain **0.779 pp**, favourable in **46.8%** of resamples.

The truncated grid `c(0.001, 0.01, 0.1, 0.5, 1)` is correct in Section 4.5,
where it is the grid over which decay is selected by Cohen's kappa; it appears
to have been copied from there into 5.7.

---

## B. Would have stopped the pipeline

### 2. The tumour order was not fixed anywhere

The bootstrap in 5.3, the within-class bootstrap in 5.9 and caret's folds all
resample by **position**:

```r
boot_idx <- sample(n_samples, n_samples, replace = TRUE)
```

So the row order of the expression matrix is part of the analysis
specification. Two matrices with identical values in a different column order
give different resamples and different published figures.

`R/utils/sample_order.R` now derives the published order once -- the column
order of the filtered count matrix restricted to the 298 analysed tumours, the
order in which samples entered `voom()` -- and `check_sample_order()` verifies
it before anything expensive runs, against the fingerprint
`4332232234224421` (the first 16 CMS labels as integers).

This guard exists because **every other assertion in Section 5 passes on a
wrong order**: `identical(rownames(expr_pool), sample_order)` is trivially true
when `sample_order` is itself wrong.

Section 03 used `unique(DF_long$Sample)` for a diagnostic print, which is the
column order of `DF_for_subscore` and *not* the published order. It now uses
the canonical derivation.

### 3. `metadata_c_f_tumour` is referenced but defined nowhere

`analysis/06_external_validation.R`, Section 6.14, in `fit_deploy()`:

```r
df$Subtype <- factor(metadata_tumour$Subtype[
  match(rownames(df), metadata_c_f_tumour$Sample)], levels = subtypes)
```

`metadata_c_f_tumour` was a session-only alias and is produced by no script
here, so Section 6.14 stopped with `object 'metadata_c_f_tumour' not found`.
The two objects were row-aligned, so matching on `metadata_tumour`'s own
identifiers is equivalent; that is what it does now. The existing
`stopifnot(!anyNA(df$Subtype))` and the coefficient check in item 4 both guard
the substitution.

### 4. The check that the Q90-Q99 sweep rests on was a `print()`

Same file. The refitted Q97 model must *be* the deployed model from Section
4.8 -- same genes, same decay, same external z-scoring, reached by a different
route. That was verified with

```r
print(all.equal(unname(coef_new), unname(coef_original), tolerance = 1e-8))
```

which cannot fail a run: on disagreement it prints a string and continues, and
the whole threshold sweep becomes uninterpretable. Now:

```r
coef_agreement <- all.equal(unname(coef_new), unname(coef_original),
                            tolerance = 1e-8)
print(coef_agreement)
stopifnot(isTRUE(coef_agreement))
```

### 5. Section 08 could not run: two inputs produced by no script

`analysis/08_wgcna.R` opened with

```r
wgcna_expr <- expr          # `expr` is not defined until 40 lines later
```

and used `mod` without ever creating it. Both were left over from the original
September session. The section now reads the stored network explicitly:

```r
wgcna_expr <- readRDS(data_path("WGCNA_input_6004genes_295samples.rds"))
mod        <- read.csv(data_path("WGCNA_gene_module_assignments.csv"))
```

Related: the section wrote a derived copy of `wgcna_expr` back into `Data/`,
overwriting its own input. That write has been removed. Derived artefacts now
go to `out/` only; `Data/` is read-only.

The network is the analysed one: top 6,000 variable genes plus CDX2,
EPM2AIP1, GUCY2C and SEMA5A, 6,004 in total, on 295 samples. Do not rebuild a
different 6,000-gene network. The Methods and the Figure 6 caption must
describe the four extra genes.

### 6. Four files were read but written by no script

| read by | expected | now written by |
|---|---|---|
| `figure_6.R` | `out/Figure6_inputs.rds` | Section 8.13 |
| `figure_7.R` | `out/pooled_survival_50genes.rds` | Section 9.9 |
| `figure_7.R` | `out/pooled_subtype_gene_cox.rds` | Section 9.9 |
| `figure_5.R` | `out/cms_pred_list_seed42.rds` | renamed to the `out/cms_pred_list.rds` that Section 6.18 writes |

`tools/check_repository.R` now walks the parse tree of every script and
fails if any derived file is read without being written somewhere.

### 7. `save_figure()` was defined inside `figure_2.R`

All eight figure scripts call it; only `figure_2.R` defined it. Figures 3-7,
S1 and S2 therefore only worked if `figure_2.R` had been run first in the same
session. Moved to `R/utils/save_figure.R`, body unchanged. The same applied to
`sym_map`, which `figure_3.R` needs and `figure_2.R` created; it now comes from
Section 4.6, beside `df_importance_50`.

`cms_cols` and `theme_fig` were defined twice, identically, in
`R/utils/plot_theme.R` and in `figure_2.R`. The duplicate is gone.

### 8. `figure_2.R` did not parse

Pasted console output had been partly commented: the numeric rows were
commented, the header rows were not.

```r
print(cumsum(rev(table(pw_subtype_score_m$Band))))

  >= Q99 Q97-Q99 Q95-Q97 Q90-Q95   < Q90      <- not a comment
#      17      50      82     164    1638
```

Both blocks removed. `analysis/06_external_validation.R` also did not parse:
two statements on one line, `... GSE86562 = 54)subtypes <- c(...)`.

### 9. `figure_5.R` declared a guard and never used it

`required <- c("fig5_dat", "ref_list", ...)` was built but no check followed,
unlike figures 3, 4 and 6. An absent object surfaced later as an opaque error.
Now wired through `require_objects()`.

### 10. `export_model.R` read from a directory nothing wrote to

It read `out/final_train_model_z_50.rds` while Section 4.7 wrote to
`results/models/`. Both sides now use `model_path()`.

### 11. Output locations were inconsistent

Five conventions were in use: `out/`, `results/`, `results/intermediate/`,
`results/models/`, `results/CV/`, plus `out/Figures/GPB/test1/` for figures 2-7
and `out/Figures/GPB/` for S1 and S2.

All output now resolves through helpers defined once in `R/00_config.R`
(`out_path()`, `table_path()`, `figure_path()`, `model_path()`, `log_path()`,
`cache_path()`), used on both sides of every save/load pair, so a rename cannot
break one side only. Most resolved paths are unchanged -- `out/*.rds` stays
`out/*.rds`.

### 12. Wholesale duplication

| script | before | after | what was duplicated |
|---|---|---|---|
| `03_feature_selection` | 62 expressions | 38 | the entire section, twice, in two formatting styles |
| `05_internal_benchmarks` | 305 | 153 | the entire section, twice |
| `06_external_validation` | 450 | 219 | the entire section twice, and Section 6.20 twice within each |
| `08_wgcna` | 254 | 131 | the entire section, twice |
| `figure_4` | - | - | an unreachable second copy of the sensitivity block |
| `07_confidence_and_clinical` | - | - | `make_ref_array()` and the `ref_list` rebuild, duplicating Section 6.5A |

The retained copy is in each case the one with the stronger assertions, plus
anything the other copy added. For Section 03 the retained copy keeps the
`nrow == 1638 && ncol == 298` and the ten-threshold size checks; for Section 05
it keeps the tumour-order fingerprint; for Section 08 it keeps the version that
computes `gsmm` rather than requiring a pre-existing copy.

Section 07's `make_ref_array()` recomputed `ref_list` for the three microarray
cohorts with the same values Section 6.5A had already produced, using the
weaker of the two implementations. Removed; `ref_list` now comes from Section 6.

### 13. Smaller items

- `01_setup_and_inputs.R` defined `PROJECT_ROOT`/`PATH` twice and split its
  library calls across two blocks. Both now live in `R/00_config.R` and
  `R/00_packages.R`.
- Nine bare console expressions (`dim(metadata)`, `table(sig_map$Vote)`,
  `final_model_50$bestTune`, ...) print interactively but are silent under
  `Rscript`. Wrapped in `print()`.
- A stray comment was welded onto a closing parenthesis in `02`
  (`contrast_names)# Retrieve annotations...`).
- `03` created ten `Ensembl_list_Q*_m` globals with `assign()`; only
  `Ensembl_list_Q97_m` is ever used. Replaced with an explicit assignment.
- `figure_s2.R` used `cohort_order` for a local size-ordering, shadowing the
  fixed display order. Renamed `cohort_by_size`.
- Six non-ASCII characters (kappa, tau, >=, minus sign, en and em dashes) were
  embedded in source. Comments now use ASCII; the six that appear in figure
  labels are `\uXXXX` escapes, so the source is locale-independent. Verified:
  every string literal parses to the identical value.
- The GSE86562 supplementary download went to `Data/GSE86562` while Section 6.3
  looked in `Data/geo/GSE86562`, so the download was wasted and the file was
  fetched twice. Both now use `Data/geo/`.
- `counts_to_logcpm()` in Section 6.1 is never called -- the sequencing cohorts
  are normalised explicitly in 6.4B. Left in place and noted here.
- Section 6 numbers two different blocks "6.14"; there is no 6.15. Left as is
  to keep the numbering stable against the manuscript's Methods.

---

## Still open

These are recorded rather than resolved.

1. **KAP230608 reports 89.1% / kappa 0.839 from the code against 88.5% / 0.830
   in the manuscript.** Not reconciled. Everything else in Section 6 agrees.

2. **`mcnemar_exact()` in Section 6.11 is defined and never called.** Its own
   comment says to run the paired comparison after joining the CMScaller
   predictions to `d_all`, and no script does that join. The McNemar figures in
   the manuscript therefore have no deposited code path. Section 7.10 performs
   a paired McNemar on the same comparison and may be what was reported; this
   needs confirming against the manuscript before submission.

3. **`out/subscore_expression_1638x298.rds`**, exported by Section 8.1, carries
   the column order of `DF_for_subscore` rather than the published tumour
   order. Nothing in the repository reads it, so it is harmless here, but a
   future session that loads it and resamples by position will silently get
   different numbers. `out/tables/sample_order_298.txt` records the published
   order alongside it.

4. **The resamples are drawn by position, not by identity.** Drawing
   identities instead would make the storage order irrelevant:

   ```r
   samp_ids <- sort(rownames(expr_pool))
   boot_ids <- sample(samp_ids, n_samples, replace = TRUE)
   boot_idx <- match(boot_ids, rownames(expr_pool))
   ```

   This produces different resamples from the published ones, so it is not
   adopted here. The explicit ordering and the fingerprint assertion are the
   mitigation.

5. **No `renv.lock`.** The analysis is sensitive to `caret`, `nnet`,
   `randomForest`, `kernlab` and `glmnet` versions. The reference session is
   R 4.4.2 with caret 7.0.1, nnet 7.3.21, randomForest 4.7.1.2, kernlab 0.9.33,
   glmnet 4.1.10, CMScaller 0.99.2, CMSclassifier 1.0.0. Run
   `renv::init()` then `renv::snapshot()` in the reference session and commit
   the lockfile.

6. **Checksums are not yet recorded.** Run
   `Rscript data-raw/verify_inputs.R --write` once in the reference
   environment to create `data-raw/checksums.sha256`.
