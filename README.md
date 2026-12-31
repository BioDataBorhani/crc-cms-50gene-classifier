# A 50-gene classifier for colorectal cancer consensus molecular subtypes

doi:10.5281/zenodo.25841147

Analysis code for the CRC CMS subtyping manuscript: signature selection,
multinomial logistic classification, internal benchmarking, external validation
across six independent cohorts, WGCNA interpretation and survival analysis.

A multinomial logistic model on 50 genes, trained on 298 TCGA colorectal
tumours, assigns consensus molecular subtypes in external cohorts without
retraining and without abstaining.

| | |
|---|---|
| Training set | 298 TCGA colorectal tumours (CMS1 44, CMS2 119, CMS3 43, CMS4 92) |
| Candidate pool | 1,638 genes, three-pipeline differential-expression consensus |
| Signature | 50 genes, the top 3% by Subtype Score (the Q97 cut) |
| Internal performance | 90.7% accuracy, kappa 0.868, mean one-vs-rest AUC 0.985 |
| External validation | 1,377 tumours profiled, 1,043 reference-labelled, six cohorts |
| Deployed model | `out/models/final_train_model_z_50.rds`, decay = 1 |

---

## Repository layout

```
.
|-- README.md
|-- DISCREPANCIES.md                 every defect found while packaging
|-- NEWS.md                          changelog
|-- CITATION.cff
|-- LICENSE
|-- run_all.R                        pipeline driver
|-- R/                               sourced, never run directly
|   |-- 00_config.R                  paths, output locations, shared constants
|   |-- 00_packages.R                every dependency, declared once
|   `-- utils/                       plot_theme, save_figure,
|                                    require_objects, sample_order
|-- analysis/                        01..09, the pipeline, run in order
|-- figures/                         figure_2..7, s1, s2; no analysis repeated
|-- tools/                           check_repository, export_model,
|                                    save_supplementary_inputs
|-- data-raw/
|   |-- manifest.csv                 every input: source, accession, URL, shape
|   |-- download_public_inputs.R     retrieval
|   |-- verify_inputs.R              SHA-256 integrity checks
|   `-- checksums.sha256             created by verify_inputs.R --write
|-- Data/                            inputs (not in version control)
`-- out/                             all output (not in version control)
    |-- tables/  figures/  models/  logs/  cache/
```

`R/` holds only code that is sourced by something else: configuration,
the dependency declaration and the shared helpers. Anything executed as a
step lives in `analysis/`, `figures/`, `tools/` or `data-raw/`, so the
difference between a library and a stage of the pipeline is visible from the
directory alone.

Nothing calls `setwd()`. No path is hard-coded to a machine. Every output
location resolves through a helper defined once in `R/00_config.R`, used on
both sides of every save/load pair.

---

## Installation

R 4.4.2 or later. From the repository root:

```r
install.packages(c(
  "dplyr", "tidyr", "tibble", "reshape2", "vroom", "readxl",
  "caret", "nnet", "randomForest", "kernlab", "glmnet", "pROC",
  "DescTools", "survival", "digest",
  "ggplot2", "patchwork", "ggrepel", "scales", "matrixStats"
))

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c(
  "limma", "edgeR", "DESeq2", "GEOquery", "Biobase",
  "biomaRt", "org.Hs.eg.db", "AnnotationDbi", "hgu133plus2.db",
  "WGCNA", "clusterProfiler", "ComplexHeatmap", "circlize"
))
```

`CMSclassifier` and `CMScaller` are not on CRAN or Bioconductor:

```r
remotes::install_github("Sage-Bionetworks/CMSclassifier")
remotes::install_github("Lothelab/CMScaller")
```

`R/00_packages.R` checks every one of these and stops with the list of
anything missing.

### Reference environment

R 4.4.2, caret 7.0.1, nnet 7.3.21, randomForest 4.7.1.2, kernlab 0.9.33,
glmnet 4.1.10, CMScaller 0.99.2, CMSclassifier 1.0.0.

The resampling figures are sensitive to these versions. See
`DISCREPANCIES.md`, open item 5.

---

## Getting the data

```bash
Rscript data-raw/download_public_inputs.R
Rscript data-raw/verify_inputs.R --write     # record the baseline once
```

`data-raw/manifest.csv` lists every input with its source, accession, landing
page, retrieval method and expected dimensions. The downloader fetches the GEO
series and the Zenodo files automatically and then reports exactly what remains,
with the page to get each one from.

Four inputs need a portal or an account and cannot be scripted:

| input | source |
|---|---|
| `cms_labels_public_all.txt` | Synapse `syn4978511` (Guinney et al. 2015) |
| `CPTAC-2/3.star_tpm.tsv`, `CPTAC-2.clinical.tsv` | GDC, projects CPTAC-2 and CPTAC-3 |
| `TCGA_CRC_raw_counts.csv`, `GTEX_CRC_raw_counts.csv` | GDC and GTEx v8 |
| `WGCNA_input_6004genes_295samples.rds`, `WGCNA_gene_module_assignments.csv` | the analysed network, deposited with this repository |

`verify_inputs.R` records a SHA-256 for every input on first run and compares
against it afterwards, so a silently replaced input is caught rather than
analysed.

---

## Running

```bash
Rscript tools/check_repository.R   # static checks, no data needed
Rscript run_all.R                  # everything
Rscript run_all.R --from 05        # section 05 onwards, then the figures
Rscript run_all.R 06 07            # those sections only
Rscript run_all.R figures          # figures only
```

Sections pass objects to one another in the global environment, so they must be
run in order within one session; `run_all.R` does that and writes a console
transcript per step to `out/logs/`.

A full run takes hours, not minutes. Section 04 fits about 10,000 models
(1,000 cross-validation iterations for each of ten thresholds) and Section 05
about 5,500.

---

## The pipeline

```
Data/  (see data-raw/manifest.csv)
  |
  v
01  inputs ......... metadata, CMS catalogue, Toil and raw count matrices
  |
  v
02  differential ... three tumour-vs-normal pipelines and three pairwise;
    expression       consensus on significance AND direction -> 1,638 candidates
  |
  v
03  signature ...... Subtype Score = MAD(subtype means) / median(within MADs)
  |                  top ceiling(1638 x 0.03) = 50 genes; fixes sample_order
  v
04  model .......... decay tuned by kappa; 1,000-iteration CV per threshold;
  |                  deployed model on all 298 tumours, z-scored, decay = 1
  +---------------------------+---------------------------+
  v                           v                           v
05  internal          06  external              08  WGCNA
    benchmarks            validation                (stored 6,004-gene network)
    - 4-arm bootstrap     - 6 cohorts, 1,043          - modules, eigengenes
    - permutation null      labelled tumours          - signature placement
    - 5 learners          - Q90-Q99 sweep             - GO enrichment
    - vs CMScaller        - vs CMScaller                  |
  |                       |                               v
  |                       v                           09  survival
  |                   07  confidence                      (965 tumours, 247
  |                       - calibration                     events; needs 08
  |                       - selective classification        for gm/sub_expr)
  |                       - CIT and marker checks
  v                       v                               v
Figure 3              Figures 4, 5, S1, S2            Figures 6, 7
          Figure 2 <- 03, 04
```

Dependencies between sections are object-level, not file-level: 07 needs
`pred_long` and `ref_list` from 06; 09 needs `gm` and `sub_expr` from 08.
`tools/check_repository.R` verifies that every file a figure reads is written
by some analysis section.

### Sections

| | what it does | key outputs |
|---|---|---|
| 01 | reads inputs; removes the four GTEx protocol anomalies | 601 samples |
| 02 | limma on Toil counts, limma on raw counts, DESeq2; tumour-vs-normal and all six pairwise CMS contrasts | 1,638 candidates |
| 03 | Subtype Score, the Q97 cut, subtype votes, the published tumour order | 50-gene signature |
| 04 | decay selection, 1,000-iteration CV at ten thresholds, the deployed model | 90.7%, kappa 0.868 |
| 05 | bootstrap arms, permutation null, five learners, CMScaller comparison | Table S4, Figure 3 |
| 06 | six external cohorts, reference labels, Q90-Q99 sweep, CMScaller | 1,043 labelled |
| 07 | calibration, selective classification at tau = 0.70, CIT and six markers | Figure 5 |
| 08 | module eigengenes, membership, signature placement, GO enrichment | Figure 6 |
| 09 | per-gene per-subtype Cox screen; signature score by subtype | Figure 7 |

### Figures

Figures reuse saved results. No model is trained, no bootstrap run and no test
recomputed in a figure script. Each writes a TIFF at 350 dpi to `out/figures/`,
sized in millimetres, as *Genomics, Proteomics & Bioinformatics* requires.

---

## Reproducibility notes

**The tumour order is part of the specification.** The bootstraps and
cross-validation folds resample by position, so the row order of the expression
matrix determines the resamples. `R/utils/sample_order.R` derives the published
order once and `check_sample_order()` verifies it against a fingerprint before
anything expensive runs. Every other assertion in Section 5 passes on a wrong
order, which is why this one exists. See `DISCREPANCIES.md`, item 2.

**Seeds.** `set.seed(42)` immediately before each CMScaller call and each
1,000-iteration CV; `set.seed(1000 + b)` at the top of each bootstrap
iteration; `set.seed(1234)` before the attribution bootstrap; `set.seed(7)`
before the shared cross-validation folds. Each is re-set immediately before the
step it governs, so no step depends on what preceded it.

**Convergence.** Every `multinom` fit in Section 5 converges -- 0 of 500
bootstrap fits reach `maxit` -- so no accuracy depends on the optimiser path.

**The WGCNA network is fixed.** 6,004 genes: the top 6,000 by variance plus
CDX2, EPM2AIP1, GUCY2C and SEMA5A, on 295 samples. Do not rebuild a different
6,000-gene network; the modules and every number in Figure 6 are tied to this
input. The four extra genes must be described as such in the Methods and in the
Figure 6 caption.

**What is checked at runtime.** The sections assert their own results: 1,638
candidates, 298 tumours with the 44/119/43/92 split, 50 signature genes,
1,377 profiled and 1,043 labelled external tumours, 18,291 Entrez-mapped genes,
module sizes 71/273/56/189/529/1123, 965 pooled survival records with 247
events. A failed assertion stops the run rather than producing a figure from
wrong inputs.

---

## Known issues

Read `DISCREPANCIES.md` before relying on any number. In brief: KAP230608
reports 89.1% from the code against 88.5% in the manuscript and is not
reconciled; `mcnemar_exact()` is defined but never called, so the McNemar
figures have no deposited code path; and there is no `renv.lock` yet.

---

## Citation

See `CITATION.cff`.

## Licence

MIT, see `LICENSE`. The input datasets carry their own terms: TCGA and GTEx via
the GDC and GTEx data use agreements, the CMS consensus labels via Synapse
`syn4978511` (Guinney et al., *Nature Medicine* 2015), and the GEO series under
their individual submissions.
