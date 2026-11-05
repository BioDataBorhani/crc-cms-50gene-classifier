# =============================================================================
# SECTION 08 - WGCNA module structure and biological interpretation
# =============================================================================
#
# Re-derives module eigengenes, module membership and gene significance from
# the STORED network, then places the 50 signature genes within it and runs GO
# biological-process enrichment per module.
# 
# The network is the one analysed for the manuscript: 6,004 genes (top 6,000 by
# variance plus CDX2, EPM2AIP1, GUCY2C and SEMA5A) on 295 samples. The four
# extra genes must be described as such in the Methods and in the Figure 6
# caption.
# 
# 48 of the 50 signature genes are present in the network; MAPK11 and KCNK1 are
# absent.
#
# -----------------------------------------------------------------------------
# Requires : Sections 01-04, and the stored network in Data/
# Produces : ME, R, P, sizes, enrich, vote_tab, gsmm, go_simp, gm, sub_expr,
#            Figure6_inputs.rds, WGCNA_gene_module_GS_MM.csv
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))

# -----------------------------------------------------------------------------
# 8.0. Check required inputs
# -----------------------------------------------------------------------------

stopifnot(
  length(Ensembl_list_Q97_m) == 50L,
  setequal(model_genes, Ensembl_list_Q97_m)
)

cat(sprintf(
  "Signature: %d genes\n",
  length(Ensembl_list_Q97_m)
))

# -----------------------------------------------------------------------------
# 8.1. Settings and export function
# -----------------------------------------------------------------------------

# Module display order, left to right in Figure 6a.
mods <- c("M5", "M3", "M6", "M4", "M2", "M1")

# `subtypes` and `cor_` come from R/00_config.R and R/00_packages.R.

exp1 <- function(path, obj) {

  stopifnot(exists(obj, inherits = TRUE))

  dir.create(
    dirname(path),
    showWarnings = FALSE,
    recursive = TRUE
  )

  saveRDS(
    get(obj, inherits = TRUE),
    path
  )

  cat("Exported", obj, "->", path, "\n")
}

exp1(
  out_path("signature_Q97_ensembl.rds"),
  "Ensembl_list_Q97_m"
)

exp1(
  out_path("dea_candidates_1638_ensembl.rds"),
  "PW_DEA_ensembls"
)

exp1(
  out_path("subscore_expression_1638x298.rds"),
  "DF_for_subscore"
)

exp1(
  out_path("subtype_score_table.rds"),
  "pw_subtype_score_m"
)

# -----------------------------------------------------------------------------
# 8.2. Prepare expression data and metadata
# -----------------------------------------------------------------------------

gm <- gene_map_et

extra <- c(
  "CDX2",
  "EPM2AIP1",
  "GUCY2C",
  "SEMA5A"
)

# The analysed network is the stored one: the top 6,000 variable genes plus
# four deliberately added CRC genes (CDX2, EPM2AIP1, GUCY2C, SEMA5A), 6,004 in
# total, on 295 samples. Do NOT rebuild a different 6,000-gene network - the
# modules, eigengenes and every number in Figure 6 are tied to this input.
#
# `expr` and `mod` were previously expected to be already in the global
# environment, and are produced by no script in this repository.
# See DISCREPANCIES.md, item 7.
wgcna_expr <- readRDS(data_path("WGCNA_input_6004genes_295samples.rds"))

mod <- read.csv(data_path("WGCNA_gene_module_assignments.csv"),
                stringsAsFactors = FALSE)

stopifnot(
  nrow(wgcna_expr) == 295L,
  ncol(wgcna_expr) == 6004L,
  all(extra %in% colnames(wgcna_expr)),
  !anyNA(wgcna_expr),
  is.data.frame(mod),
  all(c("Gene", "Module") %in% names(mod)),
  nrow(mod) == 6004L
)

cmsdf <- data.frame(
  Sample = rownames(metadata_tumour),
  CMS = as.character(metadata_tumour$Subtype),
  stringsAsFactors = FALSE
)

stopifnot(
  !anyNA(cmsdf$Sample),
  !anyNA(cmsdf$CMS),
  !anyDuplicated(cmsdf$Sample),
  all(cmsdf$CMS %in% subtypes)
)

write.csv(
  cmsdf,
  table_path("tcga_cms_labels.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 8.3. Prepare signature, candidate genes and original modules
# -----------------------------------------------------------------------------

sig_ens  <- Ensembl_list_Q97_m
cand_ens <- PW_DEA_ensembls

expr     <- wgcna_expr
sub_expr <- as.matrix(DF_for_subscore)
sub_tab  <- pw_subtype_score_m

stopifnot(
  length(sig_ens) == 50L,
  length(cand_ens) == 1638L,
  all(sig_ens %in% cand_ens),
  nrow(mod) == 6004L,
  ncol(expr) == 6004L,
  nrow(sub_expr) == 1638L,
  setequal(colnames(expr), mod$Gene),
  !anyDuplicated(mod$Gene),
  all(mod$Module %in% c(mods, "Unassigned"))
)

# Preserve the original gene order used in the expression matrix.

mod <- mod[
  match(colnames(expr), mod$Gene),
  ,
  drop = FALSE
]

stopifnot(
  identical(mod$Gene, colnames(expr))
)

# -----------------------------------------------------------------------------
# 8.4. Module sizes
# -----------------------------------------------------------------------------

sizes <- table(
  factor(mod$Module, levels = c(mods, "Unassigned"))
)[mods]

print(sizes)

cat(sprintf(
  "Assigned %d of %d; unassigned %d (%.1f%%)\n",
  sum(sizes),
  nrow(mod),
  sum(mod$Module == "Unassigned"),
  100 * mean(mod$Module == "Unassigned")
))

# -----------------------------------------------------------------------------
# 8.5. Convert Ensembl IDs to gene symbols
# -----------------------------------------------------------------------------

to_sym <- function(e) {

  gm$hgnc_symbol[
    match(
      sub("\\.\\d+$", "", e),
      gm$ensembl_gene_id
    )
  ]
}

sig_sym <- to_sym(sig_ens)

cand_sym <- unique(to_sym(cand_ens))

cand_sym <- cand_sym[
  !is.na(cand_sym) & nzchar(cand_sym)
]

stopifnot(
  sum(!is.na(sig_sym) & nzchar(sig_sym)) == 50L,
  length(unique(sig_sym)) == 50L
)

cat(sprintf(
  "Signature in network: %d of 50 (absent: %s)\n",
  sum(sig_sym %in% mod$Gene),
  paste(
    sig_sym[!(sig_sym %in% mod$Gene)],
    collapse = ", "
  )
))

# -----------------------------------------------------------------------------
# 8.6. Reconstruct module eigengenes and module membership
# -----------------------------------------------------------------------------

colr <- mod$Module[
  match(colnames(expr), mod$Gene)
]

stopifnot(!anyNA(colr))

ME <- WGCNA::moduleEigengenes(
  expr,
  colors = colr,
  excludeGrey = FALSE
)$eigengenes

colnames(ME) <- sub(
  "^ME",
  "",
  colnames(ME)
)

stopifnot(
  all(mods %in% colnames(ME))
)

# Calculate module membership for all 6,004 genes.

kme_new <- cor_(
  expr,
  ME[, mods, drop = FALSE],
  use = "p"
)

stopifnot(
  nrow(kme_new) == ncol(expr),
  identical(rownames(kme_new), colnames(expr))
)

# -----------------------------------------------------------------------------
# 8.7. Module-subtype correlations and gene significance
# -----------------------------------------------------------------------------

cms <- cmsdf$CMS[
  match(rownames(ME), cmsdf$Sample)
]

stopifnot(
  !anyNA(cms),
  all(cms %in% subtypes)
)

Y <- model.matrix(
  ~ 0 + factor(cms, levels = subtypes)
)

colnames(Y) <- subtypes

R <- cor_(
  ME[, mods, drop = FALSE],
  Y
)

P <- WGCNA::corPvalueStudent(
  R,
  nrow(expr)
)

print(round(R, 3))
print(signif(P, 2))

stopifnot(
  max(abs(R)) <= 0.8
)

# Reconstruct gene significance as correlation between each gene
# and the four CMS indicator variables.

gs_new <- cor_(
  expr,
  Y,
  use = "p"
)

colnames(gs_new) <- paste0(
  "GS.",
  subtypes
)

# Reconstruct the original GS/MM table.

gsmm <- data.frame(
  Gene = mod$Gene,
  Module = mod$Module,
  kme_new[, mods, drop = FALSE],
  Unassigned = cor_(
    expr,
    ME[, "Unassigned", drop = FALSE],
    use = "p"
  )[, 1],
  gs_new,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(
  nrow(gsmm) == 6004L,
  identical(mod$Gene, gsmm$Gene),
  identical(
    names(gsmm),
    c(
      "Gene",
      "Module",
      mods,
      "Unassigned",
      paste0("GS.", subtypes)
    )
  )
)

write.csv(
  gsmm,
  table_path("WGCNA_gene_module_GS_MM.csv"),
  row.names = FALSE
)

# Check signs of module-subtype correlations.

gs <- gsmm[
  ,
  paste0("GS.", subtypes),
  drop = FALSE
]

chk_gs <- t(
  sapply(mods, function(m) {
    colMeans(
      gs[gsmm$Module == m, , drop = FALSE]
    )
  })
)

colnames(chk_gs) <- subtypes

stopifnot(
  all(sign(R) == sign(chk_gs))
)

cat("Module-subtype sign check: passed\n")

# Bonferroni correction across 24 comparisons.

print(
  which(
    P >= 0.05 / length(P),
    arr.ind = TRUE
  )
)

# -----------------------------------------------------------------------------
# 8.8. Signature-gene enrichment across modules
# -----------------------------------------------------------------------------

cand_in <- intersect(
  cand_sym,
  mod$Gene
)

sig_in <- intersect(
  sig_sym,
  mod$Gene
)

stopifnot(
  all(sig_in %in% cand_in)
)

cat(sprintf(
  "Background: %d of %d candidates in network; %d signature genes\n",
  length(cand_in),
  length(cand_sym),
  length(sig_in)
))

mcat <- setNames(
  mod$Module,
  mod$Gene
)

cats <- c(
  mods,
  "Unassigned"
)

N <- length(cand_in)
K <- length(sig_in)

enrich <- do.call(
  rbind,
  lapply(cats, function(m) {

    n_m <- sum(mcat[cand_in] == m)
    k_m <- sum(mcat[sig_in] == m)

    ok <- n_m >= 5

    ft <- if (ok) {

      fisher.test(
        matrix(
          c(
            k_m,
            n_m - k_m,
            K - k_m,
            (N - K) - (n_m - k_m)
          ),
          nrow = 2
        )
      )

    } else {
      NULL
    }

    data.frame(
      Module = m,
      N_cand = n_m,
      N_sig = k_m,
      Expected = K * n_m / N,
      OR = if (ok) unname(ft$estimate) else NA_real_,
      P = if (ok) ft$p.value else NA_real_
    )
  })
)

enrich$FDR <- NA_real_

valid_p <- !is.na(enrich$P)

enrich$FDR[valid_p] <- p.adjust(
  enrich$P[valid_p],
  method = "BH"
)

print(
  enrich,
  digits = 3,
  row.names = FALSE
)

# Omnibus Fisher test.

om <- cbind(
  sig = enrich$N_sig,
  other = enrich$N_cand - enrich$N_sig
)

rownames(om) <- enrich$Module

set.seed(42)

print(
  fisher.test(
    om,
    simulate.p.value = TRUE,
    B = 1e5
  )
)

# -----------------------------------------------------------------------------
# 8.9. Signature-gene subtype votes
# -----------------------------------------------------------------------------

cms298 <- cmsdf$CMS[
  match(colnames(sub_expr), cmsdf$Sample)
]

stopifnot(
  !anyNA(cms298),
  all(cms298 %in% subtypes)
)

ref_mad <- sub_tab$MAD_between[
  match(
    rownames(sub_expr),
    sub_tab$EnsemblID
  )
]

stopifnot(!anyNA(ref_mad))

S <- sapply(
  subtypes,
  function(k) {
    rowMeans(
      sub_expr[
        ,
        cms298 == k,
        drop = FALSE
      ]
    )
  }
)

dev_mad <- max(
  abs(
    apply(
      S,
      1,
      function(x) mad(x, constant = 1.4826)
    ) - ref_mad
  )
)

cat(sprintf(
  "Subtype-mean reconstruction vs MAD_between: max|diff| = %.3g\n",
  dev_mad
))

stopifnot(
  dev_mad < 1e-8
)

ctr <- apply(
  S,
  1,
  median
)

dev <- S - ctr

j <- max.col(
  abs(dev),
  ties.method = "first"
)

sig_map <- data.frame(
  EnsemblID = rownames(sub_expr),
  Symbol = to_sym(rownames(sub_expr)),
  Vote = subtypes[j],
  Direction = ifelse(
    dev[cbind(seq_len(nrow(dev)), j)] > 0,
    "up",
    "down"
  ),
  stringsAsFactors = FALSE
)

sig_map <- sig_map[
  sig_map$EnsemblID %in% sig_ens,
  ,
  drop = FALSE
]

sig_map$Module <- mod$Module[
  match(sig_map$Symbol, mod$Gene)
]

sig_map$Module[
  is.na(sig_map$Module)
] <- "Not in network"

stopifnot(
  nrow(sig_map) == 50L
)

print(
  table(
    sig_map$Vote,
    sig_map$Direction
  )
)

vote_tab <- table(
  Module = factor(
    sig_map$Module,
    levels = c(
      mods,
      "Unassigned",
      "Not in network"
    )
  ),
  Votes = factor(
    sig_map$Vote,
    levels = subtypes
  )
)

print(vote_tab)

write.csv(
  sig_map,
  table_path("Fig6_signature_votes.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 8.10. GO biological process enrichment
# -----------------------------------------------------------------------------

cat(
  "org.Hs.eg.db version:",
  as.character(packageVersion("org.Hs.eg.db")),
  "\n"
)

cat(
  "clusterProfiler version:",
  as.character(packageVersion("clusterProfiler")),
  "\n"
)

go_raw <- lapply(
  setNames(mods, mods),
  function(m) {

    g <- mod$Gene[
      mod$Module == m
    ]

    e <- clusterProfiler::enrichGO(
      gene = g,
      universe = mod$Gene,
      OrgDb = org.Hs.eg.db,
      keyType = "SYMBOL",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    )

    if (
      is.null(e) ||
      nrow(as.data.frame(e)) == 0L
    ) {
      return(NULL)
    }

    e
  }
)

go_simp <- lapply(
  setNames(mods, mods),
  function(m) {

    if (is.null(go_raw[[m]])) {
      return(NULL)
    }

    s <- clusterProfiler::simplify(
      go_raw[[m]],
      cutoff = 0.7,
      by = "p.adjust",
      select_fun = min
    )

    cat(sprintf(
      "  %-3s %4d genes -> %3d terms -> %3d after collapse\n",
      m,
      sum(mod$Module == m),
      nrow(as.data.frame(go_raw[[m]])),
      nrow(as.data.frame(s))
    ))

    s
  }
)

saveRDS(
  go_simp,
  out_path("go_simplified_6modules.rds")
)

ratio_num <- function(x) {

  vapply(
    strsplit(as.character(x), "/"),
    function(z) {
      as.numeric(z[1]) / as.numeric(z[2])
    },
    numeric(1)
  )
}

MIN_COUNT <- 5
TOP_N <- 5

go_top <- do.call(
  rbind,
  lapply(
    mods[
      !vapply(
        go_simp[mods],
        is.null,
        logical(1)
      )
    ],
    function(m) {

      r <- as.data.frame(
        go_simp[[m]]
      )

      r <- r[
        r$p.adjust < 0.05 &
          r$Count >= MIN_COUNT,
        ,
        drop = FALSE
      ]

      if (!nrow(r)) {
        return(NULL)
      }

      r <- r[
        order(r$p.adjust),
        ,
        drop = FALSE
      ]

      r <- r[
        seq_len(min(TOP_N, nrow(r))),
        ,
        drop = FALSE
      ]

      data.frame(
        Module = m,
        Term = r$Description,
        Count = r$Count,
        FE = ratio_num(r$GeneRatio) /
          ratio_num(r$BgRatio),
        FDR = r$p.adjust,
        row.names = NULL
      )
    }
  )
)

print(
  go_top,
  digits = 3,
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# 8.11. Wnt-related genes in M3
# -----------------------------------------------------------------------------

m3 <- mod$Gene[
  mod$Module == "M3"
]

cat(sprintf(
  "M3 %d genes, %d map to org.Hs.eg.db\n",
  length(m3),
  sum(
    m3 %in% AnnotationDbi::keys(
      org.Hs.eg.db,
      keytype = "SYMBOL"
    )
  )
))

wnt <- c(
  "ASCL2",
  "AXIN2",
  "APCDD1",
  "LGR5",
  "NKD1",
  "NOTUM",
  "RNF43",
  "TCF7",
  "SOX9",
  "CCND1",
  "MYC",
  "EPHB2",
  "CD44",
  "LEF1",
  "TNFRSF19",
  "SP5",
  "ZNRF3",
  "TCF7L2"
)

print(
  intersect(wnt, m3)
)

# -----------------------------------------------------------------------------
# 8.12. Verify original results
# -----------------------------------------------------------------------------

# Module sizes

stopifnot(
  ncol(expr) == 6004L,
  nrow(mod) == 6004L,
  nrow(gsmm) == 6004L,
  identical(mod$Gene, gsmm$Gene)
)

stopifnot(
  identical(
    as.integer(sizes),
    c(
      71L,
      273L,
      56L,
      189L,
      529L,
      1123L
    )
  )
)

stopifnot(
  sum(mod$Module == "Unassigned") == 3763L
)

# Signature genes in the network

stopifnot(
  sum(sig_sym %in% mod$Gene) == 48L
)

stopifnot(
  setequal(
    sig_sym[!(sig_sym %in% mod$Gene)],
    c("MAPK11", "KCNK1")
  )
)

# Module-subtype correlations

stopifnot(
  abs(R["M1", "CMS4"] - 0.764) < 5e-4,
  abs(R["M3", "CMS1"] + 0.691) < 5e-4,
  abs(R["M3", "CMS2"] - 0.608) < 5e-4,
  abs(R["M4", "CMS3"] - 0.503) < 5e-4
)

# Signature-gene distribution

stopifnot(
  length(cand_in) == 1575L,
  length(sig_in) == 48L
)

stopifnot(
  identical(
    enrich$N_cand,
    c(
      0L,
      89L,
      3L,
      49L,
      123L,
      746L,
      565L
    )
  )
)

stopifnot(
  identical(
    enrich$N_sig,
    c(
      0L,
      4L,
      0L,
      4L,
      9L,
      24L,
      7L
    )
  )
)

stopifnot(
  abs(
    enrich$FDR[
      enrich$Module == "Unassigned"
    ] - 0.00604
  ) < 1e-4
)

stopifnot(
  abs(
    enrich$FDR[
      enrich$Module == "M2"
    ] - 0.02478
  ) < 1e-4
)

# Subtype votes

stopifnot(
  identical(
    as.integer(
      table(
        factor(sig_map$Vote, levels = subtypes)
      )
    ),
    c(3L, 11L, 6L, 30L)
  )
)

stopifnot(
  sum(
    sig_map$Vote == "CMS4" &
      sig_map$Direction == "down"
  ) == 0L
)

stopifnot(
  vote_tab["M1", "CMS4"] == 23L
)

# GO enrichment

stopifnot(
  identical(
    as.integer(
      sapply(
        go_simp,
        function(x) {
          if (is.null(x)) {
            0L
          } else {
            nrow(as.data.frame(x))
          }
        }
      )
    ),
    c(0L, 0L, 4L, 1L, 136L, 154L)
  )
)

cat("Section 8 verification passed\n")

# -----------------------------------------------------------------------------
# 8.13  Save Figure 6 inputs
# -----------------------------------------------------------------------------
# figures/figure_6.R reads this file. It was read but written by no script.
# See DISCREPANCIES.md, item 8.
saveRDS(
  list(mods = mods, sizes = sizes, ME = ME, R = R, P = P,
       enrich = enrich, sig_map = sig_map, vote_tab = vote_tab,
       gsmm = gsmm, mod = mod, go_simp = go_simp),
  out_path("Figure6_inputs.rds")
)

cat("\nSection 8 completed successfully.\n")
