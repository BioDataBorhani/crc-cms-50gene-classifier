# =============================================================================
# SECTION 09 - survival analysis
# =============================================================================
#
# Pools 965 tumours with outcome data across TCGA (OS), GSE39582 (OS) and
# KAP230608 (OS), 247 events, and asks two pre-specified questions:
# 
#   1. a per-gene screen of the 50 signature genes within each subtype,
#      Cox proportional hazards stratified by cohort (197 evaluable tests);
#   2. whether the mean signature score carries different prognostic weight in
#      different subtypes.
# 
# Subtype violates proportional hazards as a covariate, so it enters as a
# stratum throughout. The detectable-hazard-ratio calculation uses the
# continuous per-SD specification; the binary column is for the median-split
# Kaplan-Meier only and is never the effect estimate.
# 
# The single FDR-significant result is RAB27B in CMS2 (HR 0.614, FDR 0.027).
#
# -----------------------------------------------------------------------------
# Requires : Sections 01-06, 08
# Produces : sp (pooled survival), fit1 (gene screen), AVAIL, m1s,
#            pooled_survival_50genes.rds, pooled_subtype_gene_cox.rds
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))


# Sections 9.1
SIG     <- Ensembl_list_Q97_m
sig_sym <- gm$hgnc_symbol[match(SIG, gm$ensembl_gene_id)]
stopifnot(!anyNA(sig_sym), !any(duplicated(sig_sym)))

## the 50 signature genes on the Pipeline 1 matrix, unscaled
stopifnot(all(SIG %in% rownames(sub_expr)))
g50 <- t(sub_expr[SIG, , drop = FALSE])
colnames(g50) <- sig_sym

surv <- read.delim(data_path("TCGA_survival_data.tsv"),
                   stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("sample", "OS", "OS.time", "DSS", "DSS.time") %in% names(surv)))

## restrict to primaries so the participant key is unique - the table is
## sample-level and repeats patient outcomes across sample types
surv1 <- surv[grepl("-01$", surv$sample), ]
norm_tcga <- function(x) toupper(gsub("[^A-Za-z0-9]", "-", substr(x, 1, 12)))
stopifnot(!any(duplicated(norm_tcga(surv1$sample))))

i <- match(norm_tcga(rownames(g50)), norm_tcga(surv1$sample))
cat(sprintf("TCGA survival join: %d of %d matched\n", sum(!is.na(i)), nrow(g50)))

EXPR_sur_sub <- cbind(as.data.frame(g50),
  OS        = as.integer(surv1$OS[i]),
  OS.month  = as.numeric(surv1$OS.time[i])  / 30.4375,
  DSS       = as.integer(surv1$DSS[i]),
  DSS.month = as.numeric(surv1$DSS.time[i]) / 30.4375,
  Subtype   = as.character(metadata_tumour[rownames(g50), "Subtype"]))
rownames(EXPR_sur_sub) <- rownames(g50)

# Sections 9.2
# `subtypes` comes from R/00_config.R.

AVAIL <- list()
parts <- list()

## z-score within cohort; genes absent or invariant on a platform become 0,
## i.e. the cohort mean - so they must be RECORDED, not silently included
gene_block <- function(m, samples, cohort) {
  rownames(m) <- sub("\\.\\d+$", "", rownames(m))
  z <- matrix(0, nrow = length(samples), ncol = length(SIG),
              dimnames = list(samples, SIG))
  have <- intersect(SIG, rownames(m))
  x <- t(m[have, samples, drop = FALSE]); x <- scale(x)
  bad <- colSums(!is.finite(x)) > 0
  x[!is.finite(x)] <- 0
  z[, have] <- x
  AVAIL[[cohort]] <<- setNames(SIG %in% setdiff(have, have[bad]), SIG)
  cat(sprintf("    %d of 50 present, %d variable\n", length(have), sum(!bad)))
  as.data.frame(z)
}

## -- TCGA
tc <- EXPR_sur_sub[!is.na(EXPR_sur_sub$OS) & !is.na(EXPR_sur_sub$OS.month) &
                   EXPR_sur_sub$Subtype %in% subtypes, ]
g  <- as.data.frame(scale(as.matrix(tc[, sig_sym, drop = FALSE])))
AVAIL$TCGA <- setNames(apply(as.matrix(g), 2, function(v) sd(v) > 0), SIG)
parts$TCGA <- cbind(data.frame(Sample = rownames(tc), Cohort = "TCGA",
                               Subtype = as.character(tc$Subtype),
                               time = as.numeric(tc$OS.month),
                               event = as.integer(tc$OS), stringsAsFactors = FALSE), g)

## -- GSE39582 (months native)
ph <- Biobase::pData(getGEO("GSE39582", GSEMatrix = TRUE,
                            destdir = cache_path("geo"))[[1]])
TIME_39582 <- "os.delay (months):ch1"; EVENT_39582 <- "os.event:ch1"
stopifnot(all(c(TIME_39582, EVENT_39582) %in% names(ph)))
lab  <- ref_list$GSE39582
keep <- rownames(ph)[rownames(ph) %in% names(lab)]
keep <- keep[as.character(lab[keep]) %in% subtypes]
keep <- keep[keep %in% colnames(ens_list$GSE39582)]
tt <- suppressWarnings(as.numeric(ph[keep, TIME_39582]))
ee <- suppressWarnings(as.integer(ph[keep, EVENT_39582]))
ok <- !is.na(tt) & !is.na(ee); keep <- keep[ok]; tt <- tt[ok]; ee <- ee[ok]
parts$GSE39582 <- cbind(
  data.frame(Sample = keep, Cohort = "GSE39582", Subtype = as.character(lab[keep]),
             time = tt, event = ee, stringsAsFactors = FALSE),
  gene_block(ens_list$GSE39582, keep, "GSE39582"))

## -- KAP230608 (days / 30.4375)
meta <- as.data.frame(readxl::read_excel(data_path("sample_metadata.xlsx"),
                                         sheet = "clinical"))
meta$.id <- as.character(meta[[1]])
meta <- meta[meta$NT == "T", ]
lab  <- ref_list$KAP230608
meta <- meta[meta$.id %in% names(lab) & meta$.id %in% colnames(ens_list$KAP230608), ]
meta <- meta[as.character(lab[meta$.id]) %in% subtypes, ]
tt <- suppressWarnings(as.numeric(meta$Survival_date)) / 30.4375
ee <- ifelse(meta$Survival == "Dead", 1L, ifelse(meta$Survival == "Alive", 0L, NA_integer_))
ok <- !is.na(tt) & !is.na(ee) & tt > 0; meta <- meta[ok, ]; tt <- tt[ok]; ee <- ee[ok]
parts$KAP230608 <- cbind(
  data.frame(Sample = meta$.id, Cohort = "KAP230608",
             Subtype = as.character(lab[meta$.id]),
             time = tt, event = ee, stringsAsFactors = FALSE),
  gene_block(ens_list$KAP230608, meta$.id, "KAP230608"))

## -- combine; AVAIL must be re-keyed to symbols, since the screen looks up by symbol
stopifnot(setequal(names(AVAIL), c("TCGA", "GSE39582", "KAP230608")))
AVAIL <- lapply(AVAIL, function(v) setNames(v[SIG], sig_sym))

for (k in c("GSE39582", "KAP230608")) {
  j <- match(SIG, names(parts[[k]])); stopifnot(!anyNA(j))
  names(parts[[k]])[j] <- sig_sym
}
stopifnot(setequal(names(parts$TCGA)[-(1:5)], sig_sym))
for (k in names(parts)) parts[[k]] <- parts[[k]][, c(names(parts$TCGA)[1:5], sig_sym)]

sp <- do.call(rbind, parts); rownames(sp) <- NULL
sp$Cohort  <- factor(sp$Cohort, levels = c("GSE39582", "KAP230608", "TCGA"))
sp$Subtype <- factor(sp$Subtype, levels = subtypes)
stopifnot(is.data.frame(sp), nrow(sp) == 965L,
          !anyNA(sp$Subtype), !anyNA(sp$time), !anyNA(sp$event))
print(table(sp$Cohort, sp$Subtype)); print(sapply(AVAIL, sum))

# Sections 9.3
ev <- tapply(sp$event, list(sp$Subtype, sp$Cohort), function(x) sum(x == 1))
ev[is.na(ev)] <- 0
pw <- data.frame(Subtype = subtypes, ev, events = rowSums(ev), row.names = NULL)

## per-SD continuous covariate: var(beta_hat) ~ 1/d, so d = (z_a + z_b)^2 / log(HR)^2
pw$detectable_cont <- round(exp((1.96 + 0.8416) / sqrt(pw$events)), 2)
## 1:1 binary split (the median-split KM, NOT the screen): var ~ 4/d
pw$detectable_bin  <- round(exp(sqrt(4 * (1.96 + 0.8416)^2 / pw$events)), 2)
print(pw, row.names = FALSE)

# Sections 9.4
genes <- sig_sym

fit1 <- do.call(rbind, lapply(levels(sp$Subtype), function(st) {
  do.call(rbind, lapply(genes, function(g) {
    ##NOTE: sapply(AVAIL, `[`, g) returns names like "TCGA.RAB27B", not "TCGA",
    ## so matching cohorts on those names silently yields an empty data set.
    use <- names(AVAIL)[vapply(AVAIL, function(v) isTRUE(unname(v[g])), logical(1))]
    ds  <- sp[sp$Subtype == st & sp$Cohort %in% use, ]
    if (sum(ds$event) < 10) return(NULL)
    dd <- data.frame(time = ds$time, event = ds$event,
                     Cohort = droplevels(ds$Cohort), x = ds[[g]])
    m  <- try(coxph(Surv(time, event) ~ x + strata(Cohort), data = dd), silent = TRUE)
    if (inherits(m, "try-error")) return(NULL)
    s <- summary(m)
    data.frame(Subtype = st, Gene = g, cohorts = paste(use, collapse = "+"),
               n = nrow(ds), events = s$nevent,
               HR = s$conf.int[1, "exp(coef)"], L = s$conf.int[1, "lower .95"],
               U = s$conf.int[1, "upper .95"], P = s$coefficients[1, "Pr(>|z|)"])
  }))
}))

stopifnot(is.data.frame(fit1), nrow(fit1) == 197L)
fit1$FDR <- p.adjust(fit1$P, "BH")
cat(sprintf("tests %d | survivors %d | nominal %d (expected ~%.0f)\n",
            nrow(fit1), sum(fit1$FDR < 0.05), sum(fit1$P < 0.05), 0.05 * nrow(fit1)))
print(subset(fit1, FDR < 0.05), digits = 3, row.names = FALSE)
print(table(fit1$Subtype, fit1$P < 0.05))

# Sections 9.5
HIT <- "RAB27B"; HIT_CMS <- "CMS2"
dh <- subset(sp, Subtype == HIT_CMS); dh$x <- dh[[HIT]]
dh$Cohort <- droplevels(dh$Cohort)

one <- function(d, label) {
  f <- if (nlevels(droplevels(d$Cohort)) > 1)
         coxph(Surv(time, event) ~ x + strata(Cohort), data = d) else
         coxph(Surv(time, event) ~ x, data = d)
  s <- summary(f)
  data.frame(Group = label, events = s$nevent, HR = s$conf.int[1, 1],
             L = s$conf.int[1, 3], U = s$conf.int[1, 4], P = s$coefficients[1, 5])
}
print(rbind(one(dh, "Pooled, three cohorts"),
            one(subset(dh, Cohort != "KAP230608"), "Pooled, excluding KAP230608"),
            do.call(rbind, lapply(levels(dh$Cohort),
                                  function(k) one(subset(dh, Cohort == k), k)))),
      digits = 3, row.names = FALSE)

## cohort heterogeneity, proportional hazards
print(anova(coxph(Surv(time, event) ~ x + Cohort, data = dh),
            coxph(Surv(time, event) ~ x * Cohort, data = dh)))
print(cox.zph(coxph(Surv(time, event) ~ x + strata(Cohort), data = dh)))

## median split - for the Kaplan-Meier only, never as the effect estimate
dh$grp <- factor(ifelse(dh$x > ave(dh$x, dh$Cohort, FUN = median), "High", "Low"),
                 levels = c("Low", "High"))
print(summary(coxph(Surv(time, event) ~ grp + strata(Cohort), data = dh))$conf.int, digits = 3)

# Section 9.6
## direction distribution - what prompted the question
print(table(Subtype = fit1$Subtype, protective = fit1$HR < 1))
print(round(tapply(log(fit1$HR), fit1$Subtype, median), 3))

## mean signature score, and RAB27B adjusted for it
dh$meanZ <- rowMeans(dh[, sig_sym])
print(summary(coxph(Surv(time, event) ~ x + meanZ + strata(Cohort),
                    data = dh))$coefficients, digits = 3)

# Section 9.7
## scale within cohort (NOT within cohort x subtype) so all four slopes share a scale
sp$meanZ <- ave(rowMeans(sp[, sig_sym]), sp$Cohort, FUN = function(v) as.numeric(scale(v)))

## subtype violates proportional hazards as a covariate, so it enters as a stratum
print(cox.zph(coxph(Surv(time, event) ~ meanZ * Subtype + strata(Cohort), data = sp)))

sp$SC <- droplevels(interaction(sp$Subtype, sp$Cohort, sep = "_"))
m0s <- coxph(Surv(time, event) ~ meanZ         + strata(SC), data = sp)
m1s <- coxph(Surv(time, event) ~ meanZ:Subtype + strata(SC), data = sp)
print(anova(m0s, m1s))                      # 3 df homogeneity of slopes
print(summary(m1s)$conf.int, digits = 3)
print(cox.zph(m1s))

## robustness
for (k in levels(sp$Cohort)) {
  d <- subset(sp, Subtype == "CMS3" & Cohort == k)
  if (sum(d$event) < 5) { cat(sprintf("%-10s %d events - skipped\n", k, sum(d$event))); next }
  s <- summary(coxph(Surv(time, event) ~ meanZ, data = d))
  cat(sprintf("%-10s n=%3d events=%2d HR %.2f (%.2f-%.2f)\n", k, nrow(d), s$nevent,
              s$conf.int[1,1], s$conf.int[1,3], s$conf.int[1,4]))
}
s2 <- subset(sp, Cohort != "KAP230608"); s2$SC <- droplevels(s2$SC)
print(anova(coxph(Surv(time, event) ~ meanZ         + strata(SC), data = s2),
            coxph(Surv(time, event) ~ meanZ:Subtype + strata(SC), data = s2)))

# Section 9.8

stopifnot(
  is.data.frame(sp),
  nrow(sp) == 965L,
  sum(sp$event) == 247L
)

stopifnot(
  identical(
    as.integer(sapply(AVAIL, sum)),
    c(50L, 47L, 50L)
  )
)

stopifnot(
  is.data.frame(fit1),
  nrow(fit1) == 197L,
  sum(fit1$FDR < 0.05) == 1L
)

h <- subset(fit1, FDR < 0.05)

stopifnot(
  h$Gene == "RAB27B",
  h$Subtype == "CMS2",
  h$events == 101L,
  abs(h$HR - 0.614) < 5e-3,
  abs(h$FDR - 0.0269) < 1e-3
)

stopifnot(sum(fit1$P < 0.05) == 21L)

stopifnot(
  identical(
    as.integer(table(fit1$Subtype, fit1$HR < 1)[, "TRUE"]),
    c(8L, 32L, 41L, 12L)
  )
)

a <- anova(m0s, m1s)

stopifnot(
  abs(a$`Pr(>|Chi|)`[2] - 0.003378) < 1e-4
)

ci <- summary(m1s)$conf.int[, "exp(coef)"]

stopifnot(
  abs(ci[1] - 1.254) < 1e-2,
  abs(ci[2] - 0.830) < 1e-2,
  abs(ci[3] - 0.342) < 1e-2,
  abs(ci[4] - 1.493) < 1e-2
)

stopifnot(all(cox.zph(m1s)$table[, "p"] > 0.5))

# -----------------------------------------------------------------------------
# Section 9.9  Save
# -----------------------------------------------------------------------------
# figures/figure_7.R reads both of these. They were read but written by no
# script. See DISCREPANCIES.md, item 8.
saveRDS(sp,   out_path("pooled_survival_50genes.rds"))
saveRDS(fit1, out_path("pooled_subtype_gene_cox.rds"))

saveRDS(
  list(pooled = sp, gene_screen = fit1, availability = AVAIL,
       power = pw, interaction_model = m1s,
       interaction_anova = anova(m0s, m1s)),
  out_path("section09_survival.rds")
)

write.csv(fit1, table_path("TableS_gene_survival_screen.csv"), row.names = FALSE)
write.csv(pw,   table_path("TableS_detectable_hazard_ratios.csv"), row.names = FALSE)

cat("\nSection 9: all assertions passed\n")
