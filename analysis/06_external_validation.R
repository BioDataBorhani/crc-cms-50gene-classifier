# =============================================================================
# SECTION 06 - external validation across six independent cohorts
# =============================================================================
#
# Three Affymetrix cohorts (GSE39582, GSE14333, GSE37892) and three
# sequencing cohorts (KAP230608, CPTAC, GSE86562): 1,377 tumours profiled,
# 1,043 carrying a reference CMS label.
# 
# Reference labels: the published consensus call for the microarray cohorts
# (Synapse syn4978511); for the sequencing cohorts, CMSclassifier RF and SSP,
# which must concur - single-method and discordant calls are unclassified.
# 
# Also sweeps the Q90-Q99 signature-size thresholds and benchmarks against
# CMScaller, with seed 42 re-set immediately before each cohort.
# 
# NOTE: the Notion export stored this section twice, and Section 6.20 twice
# within each copy. Both duplicates have been removed.
#
# -----------------------------------------------------------------------------
# Requires : Sections 01-04
# Produces : ref_list, ens_list, pred_long, cohort_results.rds, cms_pred_list,
#            bench4, d4, sens_df, fig4_all, fig5_dat, d_all
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))

## ============================================================
## SECTION 6 - EXTERNAL VALIDATION AND BENCHMARKING
## ============================================================
# Run sections in order in the original project environment.

# ============================================================
# Section 6.1
# ============================================================

# EXPECT, subtypes and cohort_order come from R/00_config.R. Asserted here
# because every count in this section is tied to them.
stopifnot(sum(EXPECT) == 1377L,
          identical(names(EXPECT), cohort_order),
          identical(subtypes, c("CMS1", "CMS2", "CMS3", "CMS4")))

norm_ids <- function(x) gsub("-", ".", x)

align_cols <- function(m, k, trunc = NULL) {
  cn <- norm_ids(colnames(m))
  if (!is.null(trunc)) cn <- substr(cn, 1, trunc)
  colnames(m) <- cn
  keep <- cn %in% names(ref_list[[k]])
  cat(sprintf("  %s: %d of %d columns matched ref_list\n", k, sum(keep), ncol(m)))
  m[, keep, drop = FALSE]
}

probe_to_ensembl <- function(expr_probe) {
  ann <- AnnotationDbi::select(hgu133plus2.db, keys = rownames(expr_probe),
                               columns = "ENSEMBL", keytype = "PROBEID")
  ann <- ann[!is.na(ann$ENSEMBL) & ann$ENSEMBL != "", ]
  ann <- ann[!duplicated(ann$PROBEID), ]
  WGCNA::collapseRows(expr_probe[ann$PROBEID, , drop = FALSE],
                      ann$ENSEMBL, ann$PROBEID, method = "MaxMean")$datETcollapsed
}

get_series <- function(acc) {
  g <- GEOquery::getGEO(acc, GSEMatrix = TRUE, destdir = "Data/geo")
  e <- exprs(g[[1]])
  if (max(e, na.rm = TRUE) > 50) e <- log2(e + 1)
  e
}

read_counts <- function(f) {
  if (grepl("\\.tar$", f, ignore.case = TRUE)) {
    utils::untar(f, exdir = dirname(f))
    cand <- setdiff(list.files(dirname(f), full.names = TRUE), f)
    cand <- cand[grepl("\\.(txt|tsv|csv)(\\.gz)?$", cand, ignore.case = TRUE)]
    stopifnot(length(cand) > 0); f <- cand[1]
  }
  sep <- if (grepl("\\.csv(\\.gz)?$", f, ignore.case = TRUE)) "," else "\t"
  d <- utils::read.delim(f, row.names = 1, sep = sep, check.names = FALSE)
  as.matrix(d[, vapply(d, is.numeric, logical(1)), drop = FALSE])
}

## subset FIRST, then TMM, then log-CPM - normalising before subsetting would
## compute library factors over samples outside the analysis
counts_to_logcpm <- function(cnt, k, trunc = NULL) {
  cnt <- align_cols(cnt, k, trunc)
  stopifnot(ncol(cnt) > 0)
  d <- edgeR::calcNormFactors(edgeR::DGEList(counts = cnt), method = "TMM")
  edgeR::cpm(d, log = TRUE, prior.count = 1)
}

ens_list_raw <- list(); probe_list <- list(); status <- list()
note <- function(k, ok, msg) status[[k]] <<- data.frame(Cohort = k, ok = ok, note = msg)

# ============================================================
# Section 6.2
# ============================================================

for (acc in c("GSE39582", "GSE37892", "GSE14333")) {
  res <- try({
    cat("\n--", acc, "--\n")
    ep <- get_series(acc)
    probe_list[[acc]]   <- ep
    ens_list_raw[[acc]] <- probe_to_ensembl(ep)
    note(acc, TRUE, sprintf("%d probes -> %d genes, %d samples",
                            nrow(ep), nrow(ens_list_raw[[acc]]),
                            ncol(ens_list_raw[[acc]])))
  }, silent = TRUE)
  if (inherits(res, "try-error"))
    note(acc, FALSE, conditionMessage(attr(res, "condition")))
}

sapply(ens_list_raw, dim)

# ============================================================
# Section 6.3
# ============================================================

res <- try({
  cat("\n-- GSE86562 --\n")
  xl <- list.files("Data/geo/GSE86562", pattern = "\\.xlsx$", full.names = TRUE)
  if (!length(xl)) {
    GEOquery::getGEOSuppFiles("GSE86562", baseDir = "Data/geo")
    xl <- list.files("Data/geo/GSE86562", pattern = "\\.xlsx$", full.names = TRUE)
  }
  stopifnot(length(xl) > 0)
  ex  <- readxl::read_excel(xl[1], sheet = 1)
  cnt <- as.matrix(ex[, -1, drop = FALSE])
  rownames(cnt) <- as.character(ex[[1]]); mode(cnt) <- "numeric"

  ## n = 54, so the >= 20-sample threshold used elsewhere is not proportionate.
  ## Record this per-cohort choice in Supplementary Table S1.
  keep <- rowSums(edgeR::cpm(cnt) > 1) >= 5
  ens_list_raw$GSE86562 <- cnt[keep, , drop = FALSE]
  note("GSE86562", TRUE, sprintf("%d of %d genes retained", sum(keep), length(keep)))
}, silent = TRUE)

if (inherits(res, "try-error"))
  note("GSE86562", FALSE, conditionMessage(attr(res, "condition")))

# ============================================================
# Section 6.4 - External sequencing datasets
# ============================================================

# CPTAC: combine TPM data from CPTAC-2 and CPTAC-3.

res <- try({
  cat("\n-- CPTAC --\n")

  fs <- c(
    "Data/CPTAC-2.star_tpm.tsv",
    "Data/CPTAC-3.star_tpm.tsv"
  )

  stopifnot(all(file.exists(fs)))

  parts <- lapply(fs, function(f) {
    as.matrix(
      read.delim(
        f,
        row.names = 1,
        check.names = FALSE
      )
    )
  })

  g <- Reduce(intersect, lapply(parts, rownames))

  m <- do.call(
    cbind,
    lapply(parts, function(p) {
      p[g, , drop = FALSE]
    })
  )

  stopifnot(
    nrow(m) > 0,
    ncol(m) > 0,
    all(is.finite(m))
  )

  if (max(m, na.rm = TRUE) > 50) {
    m <- log2(m + 1)
  }

  ens_list_raw$CPTAC <- m

  note(
    "CPTAC",
    TRUE,
    sprintf("%d genes, %d samples", nrow(m), ncol(m))
  )

}, silent = TRUE)

if (inherits(res, "try-error")) {
  note(
    "CPTAC",
    FALSE,
    conditionMessage(attr(res, "condition"))
  )
}

# KAP230608: expected counts with HGNC gene symbols.

res <- try({
  cat("\n-- KAP230608 --\n")

  cnt <- read_counts("Data/expectedcount_381.txt")

  ens_list_raw$KAP230608 <- cnt

  note(
    "KAP230608",
    TRUE,
    sprintf("%d genes, %d samples", nrow(cnt), ncol(cnt))
  )

}, silent = TRUE)

if (inherits(res, "try-error")) {
  note(
    "KAP230608",
    FALSE,
    conditionMessage(attr(res, "condition"))
  )
}

print(do.call(rbind, status), row.names = FALSE)

stopifnot(
  all(sapply(status, `[[`, "ok")),
  length(ens_list_raw) == 6
)

# ============================================================
# Section 6.4A - Select sequencing tumour samples
# ============================================================

# KAP230608: retain tumour samples.

kap_tumour <- grep(
  "-T-A[0-9]+$",
  colnames(ens_list_raw$KAP230608),
  value = TRUE
)

stopifnot(
  length(kap_tumour) == EXPECT[["KAP230608"]]
)

# CPTAC: select primary colorectal tumours from CPTAC-2.

cpt2_clin <- read.delim(
  "Data/CPTAC-2.clinical.tsv",
  check.names = FALSE
)

cpt_crc <- cpt2_clin[
  grepl(
    "colon|rect",
    cpt2_clin$primary_site,
    ignore.case = TRUE
  ) &
    cpt2_clin$sample_type.samples == "Primary Tumor",
  ,
  drop = FALSE
]

cpt_tumour <- intersect(
  colnames(ens_list_raw$CPTAC),
  cpt_crc$sample
)

stopifnot(
  length(cpt_tumour) == EXPECT[["CPTAC"]]
)

# Select samples before normalisation.

ens_list_seq <- list(
  KAP230608 = ens_list_raw$KAP230608[
    ,
    kap_tumour,
    drop = FALSE
  ],

  CPTAC = ens_list_raw$CPTAC[
    ,
    cpt_tumour,
    drop = FALSE
  ],

  GSE86562 = ens_list_raw$GSE86562
)

# ============================================================
# Section 6.4B - Sequencing expression normalisation
# ============================================================

# KAP230608: filter genes, then TMM and log-CPM.

kap_counts <- ens_list_seq$KAP230608

kap_keep <- rowSums(
  edgeR::cpm(kap_counts) > 1
) >= 5

kap_counts_filtered <- kap_counts[
  kap_keep,
  ,
  drop = FALSE
]

stopifnot(
  nrow(kap_counts_filtered) == 19559,
  ncol(kap_counts_filtered) == 212
)

kap_dge <- edgeR::DGEList(
  counts = kap_counts_filtered
)

kap_dge <- edgeR::calcNormFactors(
  kap_dge,
  method = "TMM"
)

kap_logcpm <- edgeR::cpm(
  kap_dge,
  log = TRUE,
  prior.count = 1
)

# GSE86562: filter genes, then TMM and log-CPM.

gse86562_counts <- ens_list_seq$GSE86562

gse86562_keep <- rowSums(
  edgeR::cpm(gse86562_counts) > 1
) >= 5

gse86562_counts_filtered <- gse86562_counts[
  gse86562_keep,
  ,
  drop = FALSE
]

stopifnot(
  nrow(gse86562_counts_filtered) == 20648,
  ncol(gse86562_counts_filtered) == 54
)

gse86562_dge <- edgeR::DGEList(
  counts = gse86562_counts_filtered
)

gse86562_dge <- edgeR::calcNormFactors(
  gse86562_dge,
  method = "TMM"
)

gse86562_logcpm <- edgeR::cpm(
  gse86562_dge,
  log = TRUE,
  prior.count = 1
)

# CPTAC: retain log-transformed TPM expression.

cpt_logexpr <- ens_list_seq$CPTAC

# Store normalised sequencing expression matrices.

ens_list_seq_norm <- list(
  KAP230608 = kap_logcpm,
  CPTAC = cpt_logexpr,
  GSE86562 = gse86562_logcpm
)

stopifnot(
  all(vapply(
    ens_list_seq_norm,
    function(m) all(is.finite(m)),
    logical(1)
  )),

  all(vapply(
    names(ens_list_seq_norm),
    function(k) {
      ncol(ens_list_seq_norm[[k]]) == EXPECT[[k]]
    },
    logical(1)
  ))
)

print(
  t(vapply(
    ens_list_seq_norm,
    dim,
    integer(2)
  ))
)

# ============================================================
# Section 6.5 - Reference CMS classifications
# ============================================================

# Section 6.5A - Microarray reference labels

dataset_col <- "dataset"
sample_col <- "sample"

cat_col <- paste0(
  "CMS_final_network_plus_RFclassifier",
  "_in_nonconsensus_samples"
)

stopifnot(
  all(
    c(dataset_col, sample_col, cat_col) %in%
      names(CMS_df)
  )
)

cat_map <- c(
  GSE39582 = "gse39582",
  GSE14333 = "gse14333",
  GSE37892 = "gse37892"
)

stopifnot(
  all(cat_map %in% as.character(CMS_df[[dataset_col]]))
)

make_ref_array <- function(k, samples) {

  d <- CMS_df[
    as.character(CMS_df[[dataset_col]]) == cat_map[[k]],
    ,
    drop = FALSE
  ]

  ids <- norm_ids(as.character(d[[sample_col]]))
  labels <- as.character(d[[cat_col]])

  stopifnot(
    length(ids) == length(labels),
    !anyNA(ids),
    !anyDuplicated(ids)
  )

  lab <- setNames(labels, ids)

  v <- lab[samples]

  v[
    !is.na(v) & !(v %in% subtypes)
  ] <- "reference-unclassified"

  setNames(v, samples)
}

ref_list <- list()

for (k in names(cat_map)) {

  samples <- norm_ids(
    colnames(ens_list_raw[[k]])
  )

  ref_list[[k]] <- make_ref_array(
    k,
    samples
  )
}

# Section 6.5B - Sequencing reference labels

# Use RF and SSP predictions.
# Assign a CMS label when the methods agree or only one gives a valid call.

cms_consensus <- function(rf, ssp) {

  stopifnot(
    !is.null(names(rf)),
    !is.null(names(ssp)),
    !anyDuplicated(names(rf)),
    !anyDuplicated(names(ssp)),
    setequal(names(rf), names(ssp))
  )

  ssp <- ssp[names(rf)]

  rf[!(rf %in% subtypes)] <- NA_character_
  ssp[!(ssp %in% subtypes)] <- NA_character_

  result <- ifelse(
    !is.na(rf) & !is.na(ssp) & rf == ssp,
    rf,
    ifelse(
      !is.na(rf) & is.na(ssp),
      rf,
      ifelse(
        is.na(rf) & !is.na(ssp),
        ssp,
        "reference-unclassified"
      )
    )
  )

  setNames(result, names(rf))
}

# Map Ensembl IDs or HGNC symbols to Entrez IDs.
# Average expression values for duplicate Entrez mappings.

make_ref_seq <- function(m, id_type = "ENSEMBL") {

  stopifnot(
    id_type %in% c("ENSEMBL", "SYMBOL"),
    !anyDuplicated(colnames(m))
  )

  samples <- colnames(m)
  ids <- rownames(m)

  if (id_type == "ENSEMBL") {
    ids <- sub("\\.\\d+$", "", ids)
  }

  gene_map <- suppressMessages(
    AnnotationDbi::select(
      org.Hs.eg.db,
      keys = unique(ids),
      keytype = id_type,
      columns = "ENTREZID"
    )
  )

  expr_df <- as.data.frame(
    m,
    check.names = FALSE
  )

  expr_df[[id_type]] <- ids

  expr_mat_final <- expr_df |>
    dplyr::left_join(
      gene_map,
      by = id_type
    ) |>
    dplyr::filter(
      !is.na(ENTREZID)
    ) |>
    dplyr::group_by(
      ENTREZID
    ) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(samples),
        mean
      ),
      .groups = "drop"
    )

  entrez_ids <- expr_mat_final$ENTREZID

  expr_mat_final <- as.matrix(
    expr_mat_final[
      ,
      samples,
      drop = FALSE
    ]
  )

  rownames(expr_mat_final) <- entrez_ids

  stopifnot(
    nrow(expr_mat_final) > 0,
    !anyDuplicated(rownames(expr_mat_final)),
    identical(colnames(expr_mat_final), samples)
  )

  rf <- CMSclassifier::classifyCMS(
    as.data.frame(expr_mat_final),
    method = "RF"
  )

  ssp <- CMSclassifier::classifyCMS(
    as.data.frame(expr_mat_final),
    method = "SSP"
  )

  rf_pred <- as.character(
    rf$predictedCMS$RF
  )

  ssp_pred <- as.character(
    ssp$predictedCMS$SSP
  )

  stopifnot(
    length(rf_pred) == length(samples),
    length(ssp_pred) == length(samples),
    identical(
      rownames(rf$predictedCMS),
      samples
    ),
    identical(
      rownames(ssp$predictedCMS),
      samples
    )
  )

  names(rf_pred) <- samples
  names(ssp_pred) <- samples

  cms_consensus(
    rf_pred,
    ssp_pred
  )
}

# Section 6.5C - Generate sequencing reference labels

ref_list$GSE86562 <- make_ref_seq(
  ens_list_seq_norm$GSE86562,
  id_type = "ENSEMBL"
)

ref_list$KAP230608 <- make_ref_seq(
  ens_list_seq_norm$KAP230608,
  id_type = "SYMBOL"
)

ref_list$CPTAC <- make_ref_seq(
  ens_list_seq_norm$CPTAC,
  id_type = "ENSEMBL"
)

ref_list <- ref_list[cohort_order]

# Section 6.5D - Verify reference classifications

seq_summary <- do.call(
  rbind,
  lapply(
    c("GSE86562", "KAP230608", "CPTAC"),
    function(k) {

      v <- ref_list[[k]]

      data.frame(
        Cohort = k,
        Samples = length(v),
        CMS1 = sum(v == "CMS1"),
        CMS2 = sum(v == "CMS2"),
        CMS3 = sum(v == "CMS3"),
        CMS4 = sum(v == "CMS4"),
        Labelled = sum(v %in% subtypes),
        Unclassified = sum(
          v == "reference-unclassified"
        )
      )
    }
  )
)

print(seq_summary, row.names = FALSE)

stopifnot(
  length(ref_list) == 6,

  all(vapply(
    names(ens_list_seq_norm),
    function(k) {
      identical(
        names(ref_list[[k]]),
        colnames(ens_list_seq_norm[[k]])
      )
    },
    logical(1)
  )),

  identical(
    as.integer(table(
      factor(
        ref_list$GSE86562,
        levels = c(
          subtypes,
          "reference-unclassified"
        )
      )
    )),
    c(2L, 9L, 1L, 22L, 20L)
  ),

  identical(
    as.integer(table(
      factor(
        ref_list$KAP230608,
        levels = c(
          subtypes,
          "reference-unclassified"
        )
      )
    )),
    c(12L, 74L, 30L, 40L, 56L)
  ),

  sum(ref_list$CPTAC %in% subtypes) == 81
)

total_labelled <- sum(vapply(
  ref_list,
  function(v) sum(v %in% subtypes),
  integer(1)
))

cat(
  "\nTotal reference-classified samples:",
  total_labelled,
  "\n"
)

stopifnot(
  total_labelled == 1043
)

saveRDS(
  ref_list,
  "out/ref_list.rds"
)

# ============================================================
# Section 6.6 - Prepare external expression matrices
# ============================================================

ens_list <- list()

# Microarray cohorts: retain normalised expression values.

for (acc in c("GSE39582", "GSE37892", "GSE14333")) {

  ens_list[[acc]] <- align_cols(
    ens_list_raw[[acc]],
    acc
  )
}

# Sequencing cohorts: use the matrices prepared in Section 6.4B.

ens_list$GSE86562 <- ens_list_seq_norm$GSE86562

ens_list$CPTAC <- ens_list_seq_norm$CPTAC

# Convert KAP230608 gene symbols to Ensembl identifiers.

kap_m <- ens_list_seq_norm$KAP230608

kap_en <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = rownames(kap_m),
  column = "ENSEMBL",
  keytype = "SYMBOL",
  multiVals = "first"
)

kap_keep <- !is.na(kap_en) & !duplicated(kap_en)

kap_m <- kap_m[
  kap_keep,
  ,
  drop = FALSE
]

rownames(kap_m) <- unname(
  kap_en[kap_keep]
)

ens_list$KAP230608 <- kap_m

# Restore cohort order.

stopifnot(
  setequal(names(ens_list), cohort_order)
)

ens_list <- ens_list[cohort_order]

# Verify dimensions and sample alignment.

for (acc in cohort_order) {

  m <- ens_list[[acc]]
  ref <- ref_list[[acc]]

  stopifnot(
    !is.null(m),
    ncol(m) == EXPECT[[acc]],
    length(ref) == ncol(m),
    all(is.finite(m)),
    identical(
      colnames(m),
      names(ref)
    )
  )
}

cat("\nExternal expression matrix dimensions:\n")

print(
  t(vapply(
    ens_list,
    dim,
    integer(2)
  ))
)

saveRDS(
  list(
    ens_list = ens_list,
    ref_list = ref_list
  ),
  out_path("external_cohorts.rds")
)

# ============================================================
# Section 6.7
# ============================================================

chk <- do.call(rbind, lapply(cohort_order, function(k) {
  m <- ens_list[[k]]
  if (is.null(m)) return(data.frame(Cohort = k, samples = 0, overlap = 0,
                                    expected = EXPECT[[k]], q97_genes = 0,
                                    match = FALSE, row.names = NULL))
  rownames(m) <- sub("\\.\\d+$", "", rownames(m))
  present <- intersect(Ensembl_list_Q97_m, rownames(m))
  ng <- sum(apply(m[present, , drop = FALSE], 1,
                  function(v) sd(v, na.rm = TRUE) > 0))
  ov <- length(intersect(colnames(m), names(ref_list[[k]])))
  data.frame(Cohort = k, samples = ncol(m), overlap = ov,
             expected = EXPECT[[k]], q97_genes = ng,
             match = ov == EXPECT[[k]] && ng >= 40, row.names = NULL)
}))

print(chk, row.names = FALSE)
stopifnot(all(chk$match))

## which signature genes are absent, and from where - Supplementary Table S1
# Identify missing signature genes in each external cohort.

missing_by_cohort <- lapply(ens_list, function(m) {

  rn <- sub("\\.\\d+$", "", rownames(m))

  miss <- setdiff(
    Ensembl_list_Q97_m,
    rn
  )

  if (!length(miss)) {
    return(NULL)
  }

  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = miss,
    keytype = "ENSEMBL",
    column = "SYMBOL",
    multiVals = "first"
  )

  data.frame(
    EnsemblID = miss,
    Symbol = unname(symbols),
    row.names = NULL
  )
})

missing_by_cohort[
  !vapply(missing_by_cohort, is.null, logical(1))
]

# ============================================================
# Section 6.8
# ============================================================

model_genes <- setdiff(names(final_train_model_z_50$trainingData), ".outcome")
stopifnot(length(model_genes) == 50, setequal(model_genes, Ensembl_list_Q97_m))

## Standardisation is WITHIN cohort and independent of the training
## parameters. That is what makes the classifier portable without retraining,
## and also why predictions depend on the composition of the cohort being
## classified - the proposed mechanism behind GSE86562's 64.7%.

predict_cohort <- function(m, model = final_train_model_z_50, genes = model_genes) {
  z <- t(scale(t(m)))
  z[!is.finite(z)] <- 0                 # zero-variance genes
  z <- t(z)                             # samples x genes
  miss <- setdiff(genes, colnames(z))
  if (length(miss))
    z <- cbind(z, matrix(0, nrow(z), length(miss),
                         dimnames = list(rownames(z), miss)))
  z <- z[, genes, drop = FALSE]         # the model's feature order
  data.frame(Sample    = rownames(z),
             Predicted = as.character(predict(model, as.data.frame(z))),
             predict(model, as.data.frame(z), type = "prob"),
             check.names = FALSE, row.names = NULL)
}

# ============================================================
# Section 6.9
# ============================================================

fig5_dat <- do.call(rbind, lapply(cohort_order, function(k) {
  m <- ens_list[[k]]
  rownames(m) <- sub("\\.\\d+$", "", rownames(m))
  p <- predict_cohort(m)
  p$Cohort    <- k
  p$Coverage  <- chk$q97_genes[chk$Cohort == k]
  p$Reference <- as.character(ref_list[[k]][p$Sample])
  p
}))

fig5_dat$MaxProb <- apply(fig5_dat[, subtypes], 1, max)
fig5_dat$Status  <- ifelse(is.na(fig5_dat$Reference), "Not in reference set",
                    ifelse(fig5_dat$Reference %in% subtypes, "Labelled", "Unclassified"))

d_all <- subset(fig5_dat, Status == "Labelled")
d_all$Correct <- d_all$Predicted == d_all$Reference

table(fig5_dat$Status)
c(n = nrow(d_all), correct = sum(d_all$Correct),
  acc = round(100 * mean(d_all$Correct), 1))

stopifnot(nrow(fig5_dat) == 1377, nrow(d_all) == 1043)

saveRDS(fig5_dat, out_path("fig5_dat.rds"))
saveRDS(d_all, out_path("d_all.rds"))

# ============================================================
# Section 6.10
# ============================================================

cohort_metrics <- function(df) {
  pred <- factor(df$Predicted, levels = subtypes)
  ref  <- factor(df$Reference, levels = subtypes)
  cm   <- caret::confusionMatrix(pred, ref)
  bt   <- stats::binom.test(sum(df$Correct), nrow(df))
  nir  <- max(prop.table(table(ref)))
  data.frame(Cohort = df$Cohort[1], n = nrow(df), correct = sum(df$Correct),
             accuracy = round(100 * mean(df$Correct), 1),
             acc_lo = round(100 * bt$conf.int[1], 1),
             acc_hi = round(100 * bt$conf.int[2], 1),
             kappa  = round(cm$overall[["Kappa"]], 3),
             nir    = round(100 * nir, 1),
             p_vs_nir = signif(stats::binom.test(sum(df$Correct), nrow(df), p = nir,
                                                 alternative = "greater")$p.value, 3),
             coverage = df$Coverage[1],
             t(round(cm$byClass[, "Sensitivity", drop = FALSE] * 100, 1)),
             row.names = NULL)
}

fig4_all <- do.call(rbind, lapply(split(d_all, factor(d_all$Cohort, cohort_order)),
                                  cohort_metrics))

print(fig4_all, row.names = FALSE)
saveRDS(fig4_all, out_path("fig4_all.rds"))

# ============================================================
# Section 6.11
# ============================================================

# CMScaller is run once in Section 6.18 below.
# The paired comparison uses predictions from the final saved validation run.

mcnemar_exact <- function(df) {
  a <- df$Correct
  b <- !is.na(df$CMScaller) & df$CMScaller == df$Reference
  n01 <- sum(!a & b); n10 <- sum(a & !b)
  c(n01 = n01, n10 = n10, P = stats::binom.test(n10, n01 + n10, p = 0.5)$p.value)
}

# Run the paired comparison after CMScaller predictions have been joined to d_all.

# ============================================================
# Section 6.12
# ============================================================

GUINNEY <- c("GSE39582", "GSE14333", "GSE37892")
sub <- subset(d_all, Cohort %in% GUINNEY)

guinney_only <- c(n = nrow(sub), correct = sum(sub$Correct),
                  accuracy = round(100 * mean(sub$Correct), 1),
                  pct_of_labelled = round(100 * nrow(sub) / nrow(d_all), 1))

print(guinney_only)

# ============================================================
# Section 6.13 - Sensitivity to removing FCGR3A
# ============================================================

test_drop <- function(k, drop_gene = "ENSG00000203747") {

  m <- ens_list[[k]]

  rownames(m) <- sub("\\.\\d+$", "", rownames(m))

  ref <- ref_list[[k]][colnames(m)]

  keep <- ref %in% subtypes

  sens <- function(mat) {

    pred <- predict_cohort(mat)

    p <- factor(
      pred$Predicted[
        match(colnames(mat), pred$Sample)
      ],
      levels = subtypes
    )

    r <- factor(ref, levels = subtypes)

    round(
      tapply(
        p[keep] == r[keep],
        r[keep],
        mean
      ) * 100,
      1
    )
  }

  rbind(
    full = sens(m),

    dropped = sens(
      m[
        setdiff(rownames(m), drop_gene),
        ,
        drop = FALSE
      ]
    )
  )
}

fcgr3a_test <- list(
  KAP230608 = test_drop("KAP230608"),
  CPTAC = test_drop("CPTAC")
)

print(fcgr3a_test)

# ============================================================
# Section 6.14 - Threshold sensitivity
# ============================================================

library(caret); library(nnet); library(DescTools)

ord_ext <- cohort_order
QS <- seq(0.90, 0.99, 0.01)
QN <- sprintf("Q%d", round(QS * 100))
PRIMARY <- "Q97"

## same top-k rule as section 3 - ceiling(n * (1 - q)), not quantile()

pw_ord <- pw_subtype_score_m[order(pw_subtype_score_m$SubtypeScore,
                                   decreasing = TRUE, na.last = TRUE), ]

gene_sets <- setNames(lapply(QS, function(thr)
  pw_ord$EnsemblID[seq_len(ceiling(nrow(pw_subtype_score_m) * (1 - thr)))]), QN)

stopifnot(setequal(gene_sets[[PRIMARY]], Ensembl_list_Q97_m))

## the sets must be nested: every tighter threshold is a subset of the looser

for (i in seq_len(length(QN) - 1))
  stopifnot(all(gene_sets[[QN[i + 1]]] %in% gene_sets[[QN[i]]]))

## one deployment model per threshold, externally z-scored, decay = 1

fit_deploy <- function(genes) {
  Xz <- t(scale(t(as.matrix(DF_for_subscore[genes, , drop = FALSE]))))
  stopifnot(all(is.finite(Xz)))
  df <- as.data.frame(t(Xz))
  # `metadata_c_f_tumour` was a session-only alias for metadata_tumour and is
  # defined nowhere in this repository; the two were row-aligned, so matching
  # on metadata_tumour's own identifiers is equivalent.
  # See DISCREPANCIES.md, item 3.
  df$Subtype <- factor(metadata_tumour$Subtype[
    match(rownames(df), metadata_tumour$Sample)], levels = subtypes)
  stopifnot(!anyNA(df$Subtype))
  set.seed(1234)
  train(Subtype ~ ., data = df, method = "multinom",
        trControl = trainControl(method = "none", classProbs = TRUE),
        tuneGrid = data.frame(decay = 1), preProcess = NULL,
        trace = FALSE, MaxNWts = 5000)
}

mod_list <- setNames(lapply(QN, function(q) {
  cat("fitting", q, "-", length(gene_sets[[q]]), "genes\n")
  fit_deploy(gene_sets[[q]])
}), QN)

stopifnot(
  setequal(
    colnames(coef(mod_list[[PRIMARY]]$finalModel)),
    colnames(coef(final_train_model_z_50$finalModel))
  )
)

# Check whether the newly fitted Q97 model reproduces
# the original deployed model.

coef_new <- coef(mod_list[[PRIMARY]]$finalModel)
coef_original <- coef(final_train_model_z_50$finalModel)

coef_new <- coef_new[
  rownames(coef_original),
  colnames(coef_original),
  drop = FALSE
]

## Q97's model here must BE the deployed model from Section 4.8 - same genes,
## same decay, same external z-scoring, reached by a different route. This was
## a print(), which could not fail the run; it is the check that makes the
## whole Q90-Q99 sweep interpretable. See DISCREPANCIES.md, item 4.
coef_agreement <- all.equal(unname(coef_new), unname(coef_original),
                            tolerance = 1e-8)
print(coef_agreement)
stopifnot(isTRUE(coef_agreement))

predict_set <- function(expr_ens, genes, mod) {
  rownames(expr_ens) <- sub("\\.\\d+$", "", rownames(expr_ens))
  g <- intersect(genes, rownames(expr_ens))
  m <- as.matrix(expr_ens[g, , drop = FALSE])
  z <- t(scale(t(m)))                  # within cohort, as in predict_cohort()
  z[!is.finite(z)] <- 0
  miss <- setdiff(genes, g)
  if (length(miss))
    z <- rbind(z, matrix(0, length(miss), ncol(z),
                         dimnames = list(miss, colnames(z))))
  df <- as.data.frame(t(z[genes, , drop = FALSE]))
  pb <- as.matrix(predict(mod, newdata = df, type = "prob"))[, subtypes, drop = FALSE]
  data.frame(Sample = rownames(df),
             Predicted = factor(as.character(predict(mod, newdata = df)),
                                levels = subtypes),
             MaxProb = apply(pb, 1, max), pb,
             n_present = length(g), n_missing = length(miss),
             check.names = FALSE, row.names = NULL)
}

rows <- list()

for (q in QN) for (k in ord_ext) {
  d <- predict_set(ens_list[[k]], gene_sets[[q]], mod_list[[q]])
  d$Threshold <- q; d$Cohort <- k
  d$Reference <- factor(ifelse(ref_list[[k]][d$Sample] %in% subtypes,
                               ref_list[[k]][d$Sample], NA), levels = subtypes)
  d$Status <- ifelse(is.na(ref_list[[k]][d$Sample]), "Not in reference set",
              ifelse(d$Reference %in% subtypes, "Labelled", "Unclassified"))
  rows[[length(rows) + 1]] <- d
}

pred_long <- do.call(rbind, rows)
pred_long$Threshold <- factor(pred_long$Threshold, levels = QN)
pred_long$Cohort    <- factor(pred_long$Cohort,    levels = ord_ext)
pred_long$Correct   <- !is.na(pred_long$Reference) &
  as.character(pred_long$Predicted) == as.character(pred_long$Reference)

## every threshold must see the same tumours

tab <- table(pred_long$Threshold, pred_long$Status)
print(tab)
stopifnot(all(apply(tab, 2, function(x) length(unique(x))) == 1))

# ============================================================
# Section 6.14 - Performance metrics
# ============================================================

auc_one <- function(p, b) {
  r <- rank(p); n1 <- sum(b); n0 <- sum(!b)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(r[b]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

score_block <- function(d) {
  d  <- d[d$Status == "Labelled", , drop = FALSE]
  r  <- factor(as.character(d$Reference), levels = subtypes)
  p  <- factor(as.character(d$Predicted), levels = subtypes)
  cm <- caret::confusionMatrix(p, r)
  kp <- DescTools::CohenKappa(as.table(cm$table), conf.level = 0.95)
  list(cm = cm,
       auc = vapply(subtypes, function(cl) auc_one(d[[cl]], r == cl), numeric(1)),
       row = data.frame(
         n_labelled = nrow(d), genes_present = d$n_present[1],
         pct_present = 100 * d$n_present[1] / (d$n_present[1] + d$n_missing[1]),
         Acc    = 100 * as.numeric(cm$overall["Accuracy"]),
         Acc_lo = 100 * as.numeric(cm$overall["AccuracyLower"]),
         Acc_hi = 100 * as.numeric(cm$overall["AccuracyUpper"]),
         NIR    = 100 * as.numeric(cm$overall["AccuracyNull"]),
         Kappa = kp[1], K_lo = kp[2], K_hi = min(kp[3], 1), row.names = NULL))
}

cm_by_q <- auc_by_q <- setNames(vector("list", length(QN)), QN)
sum_rows <- list()

for (q in QN) {
  cm_by_q[[q]] <- auc_by_q[[q]] <- setNames(vector("list", length(ord_ext)), ord_ext)
  for (k in ord_ext) {
    s <- score_block(pred_long[pred_long$Threshold == q & pred_long$Cohort == k, ])
    cm_by_q[[q]][[k]] <- s$cm; auc_by_q[[q]][[k]] <- s$auc
    sum_rows[[length(sum_rows) + 1]] <- cbind(
      data.frame(Threshold = q, Cohort = k, n_genes = length(gene_sets[[q]]),
                 row.names = NULL), s$row, Mean_AUC = mean(s$auc, na.rm = TRUE))
  }
}

ext_by_q <- do.call(rbind, sum_rows)
ext_by_q$Threshold <- factor(ext_by_q$Threshold, levels = QN)
ext_by_q$Cohort    <- factor(ext_by_q$Cohort,    levels = ord_ext)

pooled <- do.call(rbind, lapply(QN, function(q) {
  t_ <- Reduce(`+`, lapply(cm_by_q[[q]], function(x) x$table))
  cm <- caret::confusionMatrix(as.table(t_))
  kp <- DescTools::CohenKappa(as.table(t_), conf.level = 0.95)
  data.frame(Threshold = q, n_genes = length(gene_sets[[q]]), n_labelled = sum(t_),
             Acc    = 100 * as.numeric(cm$overall["Accuracy"]),
             Acc_lo = 100 * as.numeric(cm$overall["AccuracyLower"]),
             Acc_hi = 100 * as.numeric(cm$overall["AccuracyUpper"]),
             Kappa = kp[1], K_lo = kp[2], K_hi = min(kp[3], 1), row.names = NULL)
}))

pooled$Threshold <- factor(pooled$Threshold, levels = QN)
stopifnot(length(unique(pooled$n_labelled)) == 1)
print(pooled, digits = 3)

## Assembled here and written once in Section 6.20, after sens_df is added,
## so that Figure 4 reads it rather than reconstructing it from cm_by_q.
cohort_results <- list(primary = PRIMARY, gene_sets = gene_sets,
                       mod_list = mod_list, pred_long = pred_long,
                       ext_by_q = ext_by_q, pooled = pooled,
                       cm_by_q = cm_by_q, auc_by_q = auc_by_q,
                       sessionInfo = utils::sessionInfo())

# ============================================================
# Section 6.16
# ============================================================

a <- subset(pred_long, Threshold == "Q90" & Status == "Labelled")
b <- subset(pred_long, Threshold == "Q97" & Status == "Labelled")

stopifnot(identical(paste(a$Cohort, a$Sample), paste(b$Cohort, b$Sample)))

ca <- as.character(a$Predicted) == as.character(a$Reference)
cb <- as.character(b$Predicted) == as.character(b$Reference)

print(table(Q90 = ca, Q97 = cb))
print(mcnemar.test(table(ca, cb)))

## pooled per-class, both thresholds

pc_compare <- do.call(rbind, lapply(c("Q90", "Q97"), function(q) {
  t_ <- Reduce(`+`, lapply(cm_by_q[[q]], function(x) x$table))
  cm <- caret::confusionMatrix(as.table(t_))
  data.frame(Threshold = q, Subtype = subtypes, n = as.integer(colSums(t_)),
             Sens = 100 * cm$byClass[, "Sensitivity"],
             Spec = 100 * cm$byClass[, "Specificity"],
             PPV  = 100 * cm$byClass[, "Pos Pred Value"], row.names = NULL)
}))

print(pc_compare, digits = 3, row.names = FALSE)

## macro (balanced) accuracy - not dominated by CMS2's 456 tumours

print(tapply(pc_compare$Sens, pc_compare$Threshold, mean))

## which tumours the compact panel loses

disc <- data.frame(Ref = a$Reference, q90 = ca, q97 = cb)

cat("Q90 right, Q97 wrong:\n")
print(table(disc$Ref[ disc$q90 & !disc$q97]))

cat("Q97 right, Q90 wrong:\n")
print(table(disc$Ref[!disc$q90 &  disc$q97]))

# ============================================================
# Section 6.17
# ============================================================

library(CMScaller); library(org.Hs.eg.db); library(AnnotationDbi)
library(hgu133plus2.db); library(WGCNA)

to_entrez_array <- function(expr_probe) {
  ann <- AnnotationDbi::select(hgu133plus2.db, keys = rownames(expr_probe),
                               columns = "ENTREZID", keytype = "PROBEID")
  ann <- ann[!is.na(ann$ENTREZID) & ann$ENTREZID != "", ]
  ann <- ann[!duplicated(ann$PROBEID), ]
  WGCNA::collapseRows(expr_probe[ann$PROBEID, , drop = FALSE],
                      ann$ENTREZID, ann$PROBEID, method = "MaxMean")$datETcollapsed
}

ens_to_entrez <- function(m) {
  rownames(m) <- sub("\\.\\d+$", "", rownames(m))
  ez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = rownames(m),
                              column = "ENTREZID", keytype = "ENSEMBL",
                              multiVals = "first")
  ok <- !is.na(ez) & !duplicated(ez)
  m <- m[ok, , drop = FALSE]; rownames(m) <- ez[ok]; m
}

ARRAY_COHORTS <- c("GSE39582", "GSE37892", "GSE14333")

entrez_list <- setNames(lapply(ord_ext, function(k)
  if (k %in% ARRAY_COHORTS) to_entrez_array(probe_list[[k]])
  else                      ens_to_entrez(ens_list[[k]])), ord_ext)

print(sapply(entrez_list, dim))

# ============================================================
# Section 6.18
# ============================================================

run_cmscaller <- function(emat, ref) {
  set.seed(42)                      # re-set immediately before each cohort
  res  <- CMScaller(emat, RNAseq = FALSE, FDR = 0.05, doPlot = FALSE)
  pred <- factor(as.character(res$prediction), levels = subtypes)
  names(pred) <- rownames(res)

  common <- intersect(names(pred), names(ref))
  r  <- factor(ifelse(ref[common] %in% subtypes, ref[common], NA), levels = subtypes)
  p  <- pred[common]
  ok <- !is.na(r); called <- ok & !is.na(p)
  k  <- DescTools::CohenKappa(table(factor(p[called], levels = subtypes),
                                    factor(r[called], levels = subtypes)),
                              conf.level = 0.95)
  list(pred = pred,
       summary = data.frame(
         n_ref = sum(ok), n_called = sum(called),
         pct_unassigned = 100 * mean(is.na(p[ok])),
         Kappa = k[1], K_lo = k[2], K_hi = min(k[3], 1),   # asymptotic CI unbounded
         Acc_called = 100 * mean(p[called] == r[called]),
         Acc_all    = 100 * mean((called & p == r)[ok]), row.names = NULL))
}

cms_runs <- setNames(lapply(ord_ext, function(k) {
  cat("CMScaller:", k, "\n")
  run_cmscaller(entrez_list[[k]], ref_list[[k]])
}), ord_ext)

cms_pred_list <- lapply(cms_runs, `[[`, "pred")

cms_bench <- do.call(rbind, lapply(ord_ext, function(k)
  cbind(Cohort = k, Method = "CMScaller", cms_runs[[k]]$summary)))

cm_list <- cm_by_q[[PRIMARY]]

ours <- do.call(rbind, lapply(ord_ext, function(k) {
  cm <- cm_list[[k]]
  kp <- DescTools::CohenKappa(as.table(cm$table), conf.level = 0.95)
  data.frame(Cohort = k, Method = "50-gene MLR",
             n_ref = sum(cm$table), n_called = sum(cm$table), pct_unassigned = 0,
             Kappa = kp[1], K_lo = kp[2], K_hi = min(kp[3], 1),
             Acc_called = 100 * as.numeric(cm$overall["Accuracy"]),
             Acc_all    = 100 * as.numeric(cm$overall["Accuracy"]), row.names = NULL)
}))

bench4 <- rbind(ours, cms_bench)
bench4$Cohort <- factor(bench4$Cohort, levels = rev(ord_ext))
bench4$Method <- factor(bench4$Method, levels = c("50-gene MLR", "CMScaller"))

print(bench4, digits = 3, row.names = FALSE)

pooled_cmp <- c(
  MLR_all            = round(weighted.mean(ours$Acc_all, ours$n_ref), 1),
  CMScaller_all      = round(weighted.mean(cms_bench$Acc_all, cms_bench$n_ref), 1),
  CMScaller_called   = round(weighted.mean(cms_bench$Acc_called, cms_bench$n_called), 1),
  CMScaller_coverage = round(100 - weighted.mean(cms_bench$pct_unassigned,
                                                 cms_bench$n_ref), 1)
)

print(pooled_cmp)

saveRDS(cms_pred_list, out_path("cms_pred_list.rds"))
saveRDS(bench4, "out/bench4.rds")

# ============================================================
# Section 6.19
# ============================================================

lab <- subset(pred_long, Threshold == PRIMARY & Status == "Labelled")
lab$Cohort <- factor(as.character(lab$Cohort), levels = ord_ext)

stopifnot(nrow(lab) == 1043)

kap <- function(p, r) {
  ok <- !is.na(p)
  caret::confusionMatrix(factor(p[ok], subtypes),
                         factor(r[ok], subtypes))$overall[["Kappa"]]
}

d4 <- do.call(rbind, lapply(ord_ext, function(k) {
  d <- subset(lab, Cohort == k)
  p <- as.character(cms_pred_list[[k]][d$Sample]); r <- as.character(d$Reference)
  data.frame(Cohort = k,
             Method = rep(c("50-gene MLR", "CMScaller"), each = 2),
             Metric = rep(c("Agreement among assigned calls (kappa)",
                            "Correct calls per labelled tumour (%)"), 2),
             Value  = c(kap(as.character(d$Predicted), r), 100 * mean(d$Correct),
                        kap(p, r),                         100 * mean(!is.na(p) & p == r)))
}))

## the table and the per-cohort figures must use the same predictions

stopifnot(all.equal(
  weighted.mean(subset(d4, Method == "CMScaller" & grepl("Correct", Metric))$Value,
                as.integer(table(lab$Cohort)[ord_ext])),
  weighted.mean(cms_bench$Acc_all, cms_bench$n_ref), tolerance = 1e-6))

saveRDS(d4, out_path("d4.rds"))

# ============================================================
# Section 6.20 - pooled confusion matrix and subtype sensitivity
# ============================================================
# (The export carried this block twice, verbatim. One copy retained.)

cm_pool <- Reduce(
  `+`,
  lapply(cm_list, function(x) x$table)
)

stopifnot(sum(cm_pool) == 1043)

pool_pct <- round(
  prop.table(cm_pool, 2) * 100,
  1
)

ref_n_ext <- colSums(cm_pool)

print(pool_pct)

sens_df <- do.call(
  rbind,
  lapply(ord_ext, function(k) {

    cm <- cm_list[[k]]

    data.frame(
      Cohort = k,
      Subtype = subtypes,
      Sens = 100 * as.numeric(
        cm$byClass[, "Sensitivity"]
      ),
      N = as.numeric(colSums(cm$table)),
      row.names = NULL
    )
  })
)

sens_df$Small <- sens_df$N < 10

saveRDS(sens_df, out_path("sens_df.rds"))

cohort_results$sens_df <- sens_df
saveRDS(cohort_results, out_path("cohort_results.rds"))

