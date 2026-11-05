# =============================================================================
# SECTION 07 - confidence, calibration and clinical annotation
# =============================================================================
#
# Predicted-probability behaviour of the deployed classifier on the external
# cohorts: what the model does with tumours the reference method declined, how
# well its maximum probability is calibrated, and selective classification at a
# pre-specified threshold of 0.70.
# 
# Then an orthogonal check against GSE39582's clinical annotation: the CIT
# molecular subtype and six molecular markers, used to ask whether the calls the
# reference method declined are nonetheless structured.
# 
# NOTE: tau = 0.70 is pre-specified, not tuned.
#
# -----------------------------------------------------------------------------
# Requires : Sections 01-06
# Produces : fig5_dat (with Correct and Group), cal, sel, cms_pt, pair,
#            section07_confidence.rds
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))
source(file.path(PROJECT_ROOT, "R", "utils", "require_objects.R"))


# Section 7.0
stopifnot(exists("Ensembl_list_Q97_m"), length(Ensembl_list_Q97_m) == 50)
stopifnot(length(setdiff(model_genes, Ensembl_list_Q97_m)) == 0)
cat(sprintf("signature: %d genes, %d in the model\n",
            length(Ensembl_list_Q97_m), length(model_genes)))

# -----------------------------------------------------------------------------
# 7.1  Reference labels
# -----------------------------------------------------------------------------
# make_ref_array() and the ref_list rebuild were duplicated here from Section
# 6.5A, which carries the stronger assertions. Both produced identical values,
# so the duplicate has been removed and ref_list is taken from Section 6.
# See DISCREPANCIES.md, item 5.
require_objects("ref_list", "cat_map", "ens_list_raw", "pred_long",
                "cms_pred_list", "ord_ext", "PRIMARY",
                script = "analysis/06_external_validation.R")

stopifnot(length(ref_list) == length(EXPECT),
          setequal(names(ref_list), cohort_order))

## sequencing cohorts already return "reference-unclassified" from cms_consensus(),
## so "absent" cannot arise for them - which is why they show zero below.
print(sapply(ref_list, function(v) c(labelled = sum(v %in% subtypes),
                                     unclassified = sum(v == "reference-unclassified",
                                                        na.rm = TRUE),
                                     absent = sum(is.na(v)))))

# Section 7.2
# Use the Q97 predictions generated in Section 6.14.
fig5_dat <- subset(pred_long, Threshold == PRIMARY)

fig5_dat <- fig5_dat[, setdiff(colnames(fig5_dat), "Threshold")]
rownames(fig5_dat) <- NULL

pcols <- paste0("P_", subtypes)
if (!all(pcols %in% colnames(fig5_dat))) {
  stopifnot(all(subtypes %in% colnames(fig5_dat)))
  colnames(fig5_dat)[match(subtypes, colnames(fig5_dat))] <- pcols
}

fig5_dat$MaxProb <- apply(as.matrix(fig5_dat[, pcols]), 1, max)

## Status, from the corrected ref_list
raw <- mapply(function(k, s) ref_list[[k]][s],
              as.character(fig5_dat$Cohort), as.character(fig5_dat$Sample))
fig5_dat$Reference <- ifelse(raw %in% subtypes, raw, NA_character_)
fig5_dat$Status <- factor(
  ifelse(raw %in% subtypes, "Labelled",
         ifelse(is.na(raw), "Not in reference set", "Unclassified")),
  levels = c("Labelled", "Unclassified", "Not in reference set"))

fig5_dat$Correct <- fig5_dat$Status == "Labelled" &
                    as.character(fig5_dat$Predicted) == fig5_dat$Reference

fig5_dat$Group <- factor(
  ifelse(fig5_dat$Status == "Not in reference set", NA_character_,
         ifelse(fig5_dat$Status == "Unclassified", "Reference unassigned",
                ifelse(fig5_dat$Correct, "Concordant", "Discordant"))),
  levels = c("Concordant", "Discordant", "Reference unassigned"))

fig5_dat$Cohort <- factor(as.character(fig5_dat$Cohort), levels = ord_ext)

print(table(Cohort = fig5_dat$Cohort, Status = fig5_dat$Status))
print(table(fig5_dat$Group, useNA = "ifany"))
cat(sprintf("profiled %d | reference set %d\n",
            nrow(fig5_dat), sum(fig5_dat$Status != "Not in reference set")))

lab  <- subset(fig5_dat, Status == "Labelled")
unas <- subset(fig5_dat, Status == "Unclassified")

# Section 7.3
print(table(factor(unas$Predicted, subtypes)))
print(table(unas$Cohort, factor(unas$Predicted, subtypes)))

refset <- subset(fig5_dat, Status != "Not in reference set")
dec <- with(refset, table(Cohort, Status == "Unclassified"))
print(cbind(declined = dec[, "TRUE"], total = rowSums(dec),
            pct = round(100 * dec[, "TRUE"] / rowSums(dec), 1)))
cat(sprintf("overall %d/%d = %.1f%%\n", nrow(unas), nrow(refset),
            100 * nrow(unas) / nrow(refset)))

# Section 7.4
tab <- rbind(
  declined = as.integer(table(factor(unas$Predicted, subtypes))),
  labelled = as.integer(table(factor(lab$Predicted,  subtypes))))
colnames(tab) <- subtypes
print(tab)
print(round(100 * prop.table(tab, 1), 1))
cs <- chisq.test(tab)
print(cs)
print(round(cs$residuals, 3))

# Section 7.5
pb <- subset(fig5_dat, !is.na(Group))
stopifnot(nrow(pb) == sum(fig5_dat$Status != "Not in reference set"))

print(table(pb$Group))
print(round(sapply(split(pb$MaxProb, pb$Group), median), 3))
print(round(sapply(split(pb$MaxProb, pb$Group), quantile, c(0.25, 0.75)), 3))
print(kruskal.test(MaxProb ~ Group, data = pb))
print(pairwise.wilcox.test(pb$MaxProb, pb$Group, p.adjust.method = "holm"))

# Section 7.6
P <- as.matrix(lab[, pcols])
Y <- model.matrix(~ 0 + factor(lab$Reference, levels = subtypes))
colnames(Y) <- subtypes
stopifnot(nrow(P) == nrow(Y), all(abs(rowSums(P) - 1) < 1e-8))

brier  <- mean(rowSums((P - Y)^2))
base   <- matrix(colMeans(Y), nrow(Y), length(subtypes), byrow = TRUE)
brier0 <- mean(rowSums((base - Y)^2))
cat(sprintf("\nmulticlass Brier %.4f | reference-frequency Brier %.4f | skill %.3f\n",
            brier, brier0, 1 - brier / brier0))

# Section 7.7
br  <- cut(lab$MaxProb, breaks = c(0.25, 0.5, 0.6, 0.7, 0.8, 0.9, 1),
           include.lowest = TRUE)
cal <- do.call(rbind, lapply(split(lab, br), function(d)
  data.frame(mean_p = mean(d$MaxProb), obs = mean(d$Correct),
             k = sum(d$Correct), n = nrow(d))))
cal <- cal[cal$n > 0, ]
ci  <- mapply(function(x, n) binom.test(x, n)$conf.int, cal$k, cal$n)
cal$lo <- ci[1, ]; cal$hi <- ci[2, ]
cal$excludes_pred <- cal$mean_p < cal$lo | cal$mean_p > cal$hi
print(cal, digits = 3)
stopifnot(sum(cal$n) == nrow(lab))

# Section 7.8
TAU  <- 0.70     # pre-specified, not tuned
taus <- seq(0.25, 0.95, by = 0.01)
sel  <- do.call(rbind, lapply(taus, function(t) {
  keep <- lab$MaxProb >= t
  data.frame(tau = t, coverage = 100 * mean(keep),
             acc = if (any(keep)) 100 * mean(lab$Correct[keep]) else NA_real_)
}))

i <- which.min(abs(sel$tau - TAU))
cat(sprintf("\nat tau = %.2f: coverage %.1f%%, accuracy %.1f%% (all tumours %.1f%%)\n",
            sel$tau[i], sel$coverage[i], sel$acc[i], 100 * mean(lab$Correct)))

# Section 7.9
cms_pt <- do.call(rbind, lapply(ord_ext, function(k) {
  d <- subset(lab, Cohort == k)
  stopifnot(k %in% names(cms_pred_list),
            all(d$Sample %in% names(cms_pred_list[[k]])))
  p <- cms_pred_list[[k]][d$Sample]
  data.frame(Cohort = k, n = nrow(d), called = sum(!is.na(p)),
             right = sum(!is.na(p) & as.character(p) == d$Reference))
}))
cms_pt$call_rate   <- round(100 * cms_pt$called / cms_pt$n, 1)
cms_pt$acc_called  <- round(100 * cms_pt$right  / cms_pt$called, 1)
print(cms_pt)

cms_cov <- 100 * sum(cms_pt$called) / sum(cms_pt$n)
cms_acc <- 100 * sum(cms_pt$right)  / sum(cms_pt$called)
cms_all <- 100 * sum(cms_pt$right)  / sum(cms_pt$n)
cat(sprintf("CMScaller: coverage %.1f%%, accuracy on called %.1f%%, over all labelled %.1f%%\n",
            cms_cov, cms_acc, cms_all))

j <- which.min(abs(sel$coverage - cms_cov))
cat(sprintf("classifier at matched coverage: tau %.2f, coverage %.1f%%, accuracy %.1f%%\n",
            sel$tau[j], sel$coverage[j], sel$acc[j]))

# Section 7.10
pair <- do.call(rbind, lapply(ord_ext, function(k) {
  d <- subset(lab, Cohort == k)
  p <- cms_pred_list[[k]][d$Sample]
  data.frame(ours   = d$Correct,
             theirs = !is.na(p) & as.character(p) == d$Reference,
             called = !is.na(p))
}))

## (a) restricted to the tumours CMScaller assigned - the comparison to report
tb <- with(subset(pair, called), table(ours = ours, theirs = theirs))
print(tb); print(mcnemar.test(tb))

## (b) over all labelled tumours, abstentions counted as errors
tb_all <- table(ours = pair$ours, theirs = pair$theirs)
print(tb_all); print(mcnemar.test(tb_all))

with(subset(pair, !called),
     cat(sprintf("CMScaller declined %d: classifier accuracy %.1f%%\n",
                 length(ours), 100 * mean(ours))))

# Section 7.11
gse39   <- GEOquery::getGEO("GSE39582", GSEMatrix = TRUE, getGPL = FALSE)
pheno39 <- Biobase::pData(gse39[[1]])
cat(sprintf("pheno39: %d x %d\n", nrow(pheno39), ncol(pheno39)))

## anchors on "key:" so kras.mutation does not match kras.mutation.dna or
## kras.mutation.exon.number - a submitter error in this GEO deposit.
## Use the M/WT summary fields only.
get_field <- function(ph, key) {
  cc  <- ph[, grep("^characteristics_ch1", colnames(ph)), drop = FALSE]
  pat <- paste0("^\\s*\\Q", key, "\\E\\s*:\\s*")
  out <- rep(NA_character_, nrow(ph))
  for (j in seq_len(ncol(cc))) {
    v   <- as.character(cc[[j]])
    hit <- grepl(pat, v, perl = TRUE) & is.na(out)
    out[hit] <- sub(pat, "", v[hit], perl = TRUE)
  }
  out <- trimws(out)
  out[out %in% c("", "NA", "N/A", "n/a", "ND")] <- NA
  setNames(out, rownames(ph))
}

for (k in c("mmr.status", "cimp.status", "cin.status", "kras.mutation",
            "braf.mutation", "tp53.mutation", "cit.molecularsubtype")) {
  cat("\n==", k, "==\n"); print(table(get_field(pheno39, k), useNA = "ifany"))
}

# Section 7.12
cit_raw <- get_field(pheno39, "cit.molecularsubtype")

f39 <- subset(fig5_dat, Cohort == "GSE39582")
stopifnot(all(f39$Sample %in% names(cit_raw)))
f39$CIT <- cit_raw[f39$Sample]

print(table(Status = f39$Status, CIT_missing = is.na(f39$CIT)))

lab39 <- subset(f39, Status == "Labelled"     & !is.na(CIT))
una39 <- subset(f39, Status == "Unclassified" & !is.na(CIT))
cat(sprintf("labelled with CIT %d | unassigned with CIT %d\n", nrow(lab39), nrow(una39)))

# Section 7.13
ctrl <- table(CIT = lab39$CIT, Reference = factor(lab39$Reference, subtypes))
print(ctrl)
print(round(100 * prop.table(ctrl, 1), 1))
set.seed(42)
print(fisher.test(ctrl, simulate.p.value = TRUE, B = 1e5))

prof <- as.matrix(prop.table(ctrl, 1))
stopifnot(all(rowSums(ctrl) >= 10))

stopifnot(
  sum(ctrl) == nrow(lab39),
  sum(ctrl) == 519,
  identical(
    as.integer(rowSums(ctrl)),
    c(113L, 91L, 72L, 58L, 140L, 45L)
  ),
  all(rowSums(ctrl) >= 10)
)

# Section 7.14
score <- function(cit, cms) prof[cbind(as.character(cit), as.character(cms))]

pr   <- as.character(una39$Predicted)
obs  <- mean(score(una39$CIT, pr))
set.seed(42)
perm <- replicate(10000, mean(score(una39$CIT, sample(pr))))
pval <- (1 + sum(perm >= obs)) / (1 + length(perm))
cat(sprintf("\nmean CIT-implied probability of the assigned CMS: %.3f | permutation mean %.3f | P = %.4f\n",
            obs, mean(perm), pval))

print(table(CIT = una39$CIT, Assigned = factor(una39$Predicted, subtypes)))
print(round(100 * prop.table(table(CIT = una39$CIT,
                             Assigned = factor(una39$Predicted, subtypes)), 1), 1))

# Section 7.15
ref39  <- subset(f39, Status != "Not in reference set" & !is.na(CIT))
tb_dec <- table(CIT = ref39$CIT, Declined = ref39$Status == "Unclassified")
print(tb_dec)
print(round(100 * prop.table(tb_dec, 1)[, 2], 1))
set.seed(42)
print(fisher.test(tb_dec, simulate.p.value = TRUE, B = 1e5))

# Section 7.16
markers <- list(dMMR = c(field = "mmr.status",    pos = "dMMR"),
                BRAF = c(field = "braf.mutation", pos = "M"),
                KRAS = c(field = "kras.mutation", pos = "M"),
                CIN  = c(field = "cin.status",    pos = "+"),
                CIMP = c(field = "cimp.status",   pos = "+"),
                TP53 = c(field = "tp53.mutation", pos = "M"))

## pre-specified contrast per marker, fixed before computation
contrasts <- list(dMMR = "CMS1", BRAF = "CMS1", KRAS = "CMS3",
                  CIN = c("CMS2", "CMS4"), CIMP = "CMS1", TP53 = "CMS2")

marker_tab <- function(d, grp) do.call(rbind, lapply(names(markers), function(m) {
  v   <- get_field(pheno39, markers[[m]]["field"])[d$Sample]
  pos <- v == markers[[m]]["pos"]
  g   <- factor(as.character(grp), subtypes)
  ok  <- !is.na(pos) & !is.na(g)
  fr  <- tapply(pos[ok], g[ok], function(x) 100 * mean(x))
  nn  <- tapply(pos[ok], g[ok], length)
  p   <- tryCatch(fisher.test(table(g[ok] %in% contrasts[[m]], pos[ok]))$p.value,
                  error = function(e) NA_real_)
  data.frame(marker = m, setNames(as.list(round(fr, 1)), 
    paste0(subtypes, "_pct")), setNames(as.list(nn), 
    paste0(subtypes, "_n")), P = signif(p, 3), check.names = FALSE)
}))

cat("\n-- positive control: labelled tumours, grouped by reference label --\n")
print(marker_tab(lab39, lab39$Reference))
cat("\n-- test: unassigned tumours, grouped by assigned subtype --\n")
print(marker_tab(una39, una39$Predicted))

# -----------------------------------------------------------------------------
# 7.17  Save
# -----------------------------------------------------------------------------
# Figure 5 needs this `fig5_dat`, which carries Correct and Group. Section 6.9
# builds a different object of the same name without those columns, so the two
# are saved under different names. See DISCREPANCIES.md, item 6.
saveRDS(fig5_dat, out_path("fig5_dat_confidence.rds"))

saveRDS(
  list(fig5_dat = fig5_dat, calibration = cal, selective = sel,
       cmscaller_operating_point = cms_pt, paired = pair,
       brier = c(model = brier, reference_frequency = brier0,
                 skill = 1 - brier / brier0),
       cit_control = ctrl, cit_decline = tb_dec),
  out_path("section07_confidence.rds")
)

write.csv(cal, table_path("TableS_calibration.csv"), row.names = FALSE)
write.csv(sel, table_path("TableS_selective_classification.csv"),
          row.names = FALSE)
