# =============================================================================
# SECTION 02 - differential expression and candidate selection
# =============================================================================
#
# Three independent tumour-versus-normal pipelines (limma on Toil expected
# counts, limma on raw counts, DESeq2 on raw counts) and the same three applied
# pairwise across CMS subtypes. A gene becomes a candidate when all three agree
# on significance and direction, and when it is significant in at least two of
# the six pairwise contrasts.
# 
# Candidate pool: 1,638 genes.
#
# -----------------------------------------------------------------------------
# Requires : Section 01
# Produces : gene_map, get_gene_map, normalised inputs, PW_DEA_ensembls,
#            PW_DEA_selected, metadata_tumour, v_et, gene_map_et
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))


# Section 2.0: Ensembl gene annotations (release 108)

# Define the annotation file
annotation_file <- cache_path("ensembl108_gene_map.rds")

# Create the directory if necessary
dir.create(dirname(annotation_file),
           recursive = TRUE, showWarnings = FALSE)

# Load annotations if available; otherwise download them
if (file.exists(annotation_file)) {

  message("Loading saved Ensembl release 108 annotations...")
  gene_map <- readRDS(annotation_file)
} else {
  message("Downloading Ensembl release 108 annotations...")
  ensembl <- biomaRt::useEnsembl(biomart = "genes",
    dataset = "hsapiens_gene_ensembl", version = 108)
  gene_map <- biomaRt::getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol", "gene_biotype"),
    mart = ensembl)

  # Save annotations for future use
  saveRDS(gene_map, annotation_file)
  message("Annotations saved successfully.")
}

required_columns <- c("ensembl_gene_id", "hgnc_symbol", "gene_biotype")

stopifnot(
  all(required_columns %in% names(gene_map)),
  nrow(gene_map) > 0
)

# Retrieve annotations for selected genes
get_gene_map <- function(ids) {

  ids <- unique(gsub("\\.\\d+$", "", ids))

  gene_map[gene_map$ensembl_gene_id %in% ids, , drop = FALSE]
}

# Section 2.1
## DESeq2 results must be renamed to logFC / adj.P.Val BEFORE calling these
annotate_pc <- function(tt, gene_map) {
  tt %>%
    tibble::rownames_to_column("VersionID") %>%
    mutate(ensembl_gene_id = gsub("\\.\\d+$", "", VersionID)) %>%
    left_join(gene_map, by = "ensembl_gene_id") %>%
    mutate(hgnc_symbol = ifelse(is.na(hgnc_symbol) | hgnc_symbol == "",
                                ensembl_gene_id, hgnc_symbol)) %>%
    filter(gene_biotype == "protein_coding") %>%
    distinct(ensembl_gene_id, .keep_all = TRUE) %>%
    dplyr::rename(EnsemblID = ensembl_gene_id, Gene = hgnc_symbol) %>%
    dplyr::select(-gene_biotype, -VersionID)
}

## BH P < 0.05 and |log2FC| > 1, identically for all three pipelines
flag_de <- function(df, padj = 0.05, lfc = 1) {
  df %>% mutate(
    Significant = !is.na(adj.P.Val) & adj.P.Val < padj & abs(logFC) > lfc,
    UpDown = case_when(!Significant  ~ "NotSignificant",
                       logFC >  lfc  ~ "UpRegulated",
                       logFC < -lfc  ~ "Downregulated"))
}

# Section 2.2
# Align the union of gene IDs explicitly. Absent genes are set to zero.
all_ensembls <- union(rownames(tumour_counts), rownames(gtex_counts))
align_counts <- function(mat, ids) {
  mat <- as.matrix(mat)
  stopifnot(!anyDuplicated(rownames(mat)), !anyDuplicated(colnames(mat)))
  out <- matrix(0, nrow = length(ids), ncol = ncol(mat),
                dimnames = list(ids, colnames(mat)))
  out[rownames(mat), ] <- mat
  out
}
tumour_counts_all <- align_counts(tumour_counts, all_ensembls)
gtex_counts_all <- align_counts(gtex_counts, all_ensembls)
counts <- cbind(tumour_counts_all, gtex_counts_all)
stopifnot(!anyNA(counts), ncol(counts) == 1469L)

consensus_samples <- intersect(colnames(counts), rownames(metadata))   # 603

# Exclude samples identified during data quality control.
# Six samples are listed; two are present in the raw-count dataset.
exclude <- c("GTEX_WFON_1426_SM_5CHT1", "GTEX_SUCS_1026_SM_5CHTC",
             "GTEX_WFG8_1726_SM_5CHTE", "GTEX_WFG8_1526_SM_5CHSI",
             "TCGA_D5_6541", "GTEX_12WSJ_1526_SM_5GCNI")

counts_f    <- counts[, setdiff(consensus_samples, exclude)]
metadata_rc <- metadata[colnames(counts_f), ]

stopifnot(ncol(counts_f) == 601, all(colnames(counts_f) == rownames(metadata_rc)))

# Section 2.3
metadata_ec <- metadata_f[intersect(rownames(metadata_f),
                                    colnames(a_CRC_normal_expected_counts_f)), ]
expr_mat_ec <- as.matrix(a_CRC_normal_expected_counts_f[, rownames(metadata_ec)])

stopifnot(ncol(expr_mat_ec) == 601,
          setequal(colnames(expr_mat_ec), colnames(counts_f)))   # same 601

# Section 2.4
group_ec <- factor(sub(" Sample$", "", metadata_ec$condition),
                   levels = c("Normal", "Tumour"))
dge_ec_f <- edgeR::DGEList(counts = expr_mat_ec, group = group_ec)

## Pipeline 1 uses edgeR's filterByExpr (defaults) - Methods 2.2 needs this stated
keep_ec   <- filterByExpr(dge_ec_f, group = group_ec)
dge_ec_ff <- dge_ec_f[keep_ec, , keep.lib.sizes = FALSE]
dge_ec_ff <- calcNormFactors(dge_ec_ff, method = "upperquartile")

design_ec <- model.matrix(~ 0 + group_ec); colnames(design_ec) <- levels(group_ec)
v_ec    <- voom(dge_ec_ff, design_ec, plot = FALSE)
efit_ec <- eBayes(contrasts.fit(lmFit(v_ec, design_ec),
                  makeContrasts(Tumour - Normal, levels = design_ec)))

results_ec <- topTable(efit_ec, coef = 1, adjust = "BH", number = Inf)

DEA_CRC_Normal_ec <- results_ec %>%
  annotate_pc(get_gene_map(rownames(results_ec))) %>% flag_de()
DEA_CRC_Normal_ec_sig <- filter(DEA_CRC_Normal_ec, Significant)

# Section 2.5
group_rc <- factor(sub(" Sample$", "", metadata_rc$condition),
                   levels = c("Normal", "Tumour"))
dge_rc_f <- edgeR::DGEList(counts = as.matrix(counts_f), group = group_rc)

keep_rc   <- rowSums(cpm(dge_rc_f) > 1) >= 20
dge_rc_ff <- dge_rc_f[keep_rc, , keep.lib.sizes = FALSE]
dge_rc_ff <- calcNormFactors(dge_rc_ff, method = "TMM")

design_rc <- model.matrix(~ 0 + group_rc); colnames(design_rc) <- levels(group_rc)
v_rc    <- voom(dge_rc_ff, design_rc, plot = FALSE)
efit_rc <- eBayes(contrasts.fit(lmFit(v_rc, design_rc),
                  makeContrasts(Tumour - Normal, levels = design_rc)))

results_rc <- topTable(efit_rc, coef = 1, adjust = "BH", number = Inf)

DEA_CRC_Normal_rc <- results_rc %>%
  annotate_pc(get_gene_map(rownames(results_rc))) %>% flag_de()
DEA_CRC_Normal_rc_sig <- filter(DEA_CRC_Normal_rc, Significant)

# Section 2.6
metadata_rd <- metadata_rc
metadata_rd$clean_condition <- factor(sub(" Sample$", "", metadata_rd$condition),
                                      levels = c("Normal", "Tumour"))

dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = metadata_rd,
                              design = ~ clean_condition)
keep_rd <- rowSums(counts(dds) >= 10) >= 20
dds_rd  <- DESeq(dds[keep_rd, ])          # estimateSizeFactors is called internally

res_rd <- results(dds_rd, contrast = c("clean_condition", "Tumour", "Normal"))

DEA_CRC_Normal_rd <- as.data.frame(res_rd) %>%
  dplyr::rename(logFC = log2FoldChange, adj.P.Val = padj) %>%
  annotate_pc(get_gene_map(rownames(res_rd))) %>% flag_de()
DEA_CRC_Normal_rd_sig <- filter(DEA_CRC_Normal_rd, Significant)

# Section 2.7: Tumour-versus-normal consensus (three methods)
# Reapply the same flagging rule to prevent stale objects lacking UpDown.

DEA_CRC_Normal_ec_sig <- dplyr::filter(DEA_CRC_Normal_ec, Significant)
DEA_CRC_Normal_rc_sig <- dplyr::filter(DEA_CRC_Normal_rc, Significant)
DEA_CRC_Normal_rd_sig <- dplyr::filter(DEA_CRC_Normal_rd, Significant)

elimma_df <- dplyr::filter(DEA_CRC_Normal_ec_sig, !is.na(Gene), Gene != "")
rlimma_df <- dplyr::filter(DEA_CRC_Normal_rc_sig, !is.na(Gene), Gene != "")
rdeseq_df <- dplyr::filter(DEA_CRC_Normal_rd_sig, !is.na(Gene), Gene != "")

consensus_EnID <- Reduce(intersect, list(elimma_df$EnsemblID,
                                         rlimma_df$EnsemblID,
                                         rdeseq_df$EnsemblID))
dir_consensus <- function(dir) {
  Reduce(intersect, lapply(list(elimma_df, rlimma_df, rdeseq_df),
    function(d) d$EnsemblID[d$EnsemblID %in% consensus_EnID &
                             !is.na(d$UpDown) & d$UpDown == dir]))
}
ensembl_up <- dir_consensus("UpRegulated")
ensembl_down <- dir_consensus("Downregulated")
gDE_ensemblid_list <- unique(c(ensembl_up, ensembl_down))
gDE_gene_list <- unique(elimma_df$Gene[
  elimma_df$EnsemblID %in% gDE_ensemblid_list])

consensus_summary <- c(all_three = length(consensus_EnID),
                       up = length(ensembl_up), down = length(ensembl_down),
                       direction_consistent = length(gDE_ensemblid_list),
                       symbols = length(gDE_gene_list))
print(consensus_summary)

# Section 2.8
metadata_tumour <- metadata_rc[metadata_rc$condition == "Tumour Sample", ]
metadata_tumour$Subtype <- factor(metadata_tumour$Subtype)

stopifnot(identical(levels(metadata_tumour$Subtype),
    c("CMS1", "CMS2", "CMS3", "CMS4")))

counts_tf <- counts_f[, rownames(metadata_tumour)]
counts_tf[is.na(counts_tf)] <- 0
stopifnot(ncol(counts_tf) == 298)

contrast_names <- c("CMS1_vs_CMS2","CMS1_vs_CMS3","CMS1_vs_CMS4",
                    "CMS2_vs_CMS3","CMS2_vs_CMS4","CMS3_vs_CMS4")

## --- Pipeline 2 (rc): limma on raw counts ---------------------------------
group_t  <- factor(metadata_tumour$Subtype)
dge_t    <- edgeR::DGEList(counts = as.matrix(counts_tf), group = group_t)
dge_tff  <- dge_t[rowSums(cpm(dge_t) > 1) >= 20, , keep.lib.sizes = FALSE]
dge_tff  <- calcNormFactors(dge_tff, method = "TMM")

design_t <- model.matrix(~ 0 + group_t); colnames(design_t) <- levels(group_t)
cm_t <- makeContrasts(CMS1 - CMS2, CMS1 - CMS3, CMS1 - CMS4,
                       CMS2 - CMS3, CMS2 - CMS4, CMS3 - CMS4, levels = design_t)
efit_t <- eBayes(contrasts.fit(lmFit(voom(dge_tff, design_t, plot = FALSE),
                                     design_t), contrasts = cm_t))

# Retrieve annotations for genes included in this analysis.
gene_map_t <- get_gene_map(rownames(efit_t$coefficients))

DEA_results_rc_t <- setNames(lapply(seq_along(contrast_names), function(i)
  topTable(efit_t, coef = i, number = Inf, adjust.method = "BH") %>%
    annotate_pc(gene_map_t) %>% flag_de() %>% filter(Significant)),
  contrast_names)

## --- Pipeline 3 (rd): DESeq2 ----------------------------------------------
dds_t  <- DESeqDataSetFromMatrix(counts_tf, metadata_tumour, design = ~ Subtype)
dds_tf <- DESeq(dds_t[rowSums(counts(dds_t) >= 10) >= 20, ])
gene_map_td <- get_gene_map(rownames(dds_tf))

DEG_results_rc_t <- setNames(lapply(combn(levels(metadata_tumour$Subtype), 2,
                                          simplify = FALSE), function(cmp)
  as.data.frame(results(dds_tf, contrast = c("Subtype", cmp[1], cmp[2]))) %>%
    dplyr::rename(logFC = log2FoldChange, adj.P.Val = padj) %>%
    annotate_pc(gene_map_td) %>% flag_de() %>% filter(Significant)),
  contrast_names)

## --- Pipeline 1 (ec): limma on Toil expected counts, 298 tumours ----------
expr_mat_ec_t <- expr_mat_ec[, rownames(metadata_tumour)]
stopifnot(ncol(expr_mat_ec_t) == 298)

group_et <- factor(metadata_tumour$Subtype)
dge_et   <- edgeR::DGEList(counts = expr_mat_ec_t, group = group_et)

## Pipeline 1's filter, as in 2.4 - note `group` is now Subtype, not condition
keep_et  <- filterByExpr(dge_et, group = group_et)
dge_etff <- dge_et[keep_et, , keep.lib.sizes = FALSE]
dge_etff <- calcNormFactors(dge_etff, method = "upperquartile")

design_et <- model.matrix(~ 0 + group_et); colnames(design_et) <- levels(group_et)
cm_et <- makeContrasts(CMS1 - CMS2, CMS1 - CMS3, CMS1 - CMS4,
                        CMS2 - CMS3, CMS2 - CMS4, CMS3 - CMS4, levels = design_et)

v_et    <- voom(dge_etff, design_et, plot = FALSE)
efit_et <- eBayes(contrasts.fit(lmFit(v_et, design_et), contrasts = cm_et))

# Gene annotations
gene_map_et <- get_gene_map(rownames(efit_et$coefficients))

DEA_results_ec_t <- setNames(lapply(seq_along(contrast_names), function(i)
  topTable(efit_et, coef = i, number = Inf, adjust.method = "BH") %>%
    annotate_pc(gene_map_et) %>% flag_de() %>% filter(Significant)),
  contrast_names)

# Section 2.9: Pairwise consensus and tumour-versus-normal intersection
# Use verified Ensembl IDs directly. No symbol remapping is needed.
comparisons <- list(EC_lt = DEA_results_ec_t,
                    RC_lt = DEA_results_rc_t,
                    RC_dt = DEG_results_rc_t)

consensus_list <- setNames(lapply(contrast_names, function(con) {
  ids <- Reduce(intersect, lapply(comparisons,
                                  function(cm) unique(cm[[con]]$EnsemblID)))
  dplyr::bind_rows(lapply(names(comparisons), function(mn) {
    d <- comparisons[[mn]][[con]]
    transform(d[d$EnsemblID %in% ids,
                c("EnsemblID", "Gene", "logFC", "adj.P.Val", "UpDown")],
              Method = mn, Contrast = con)
  }))
}), contrast_names)

all_PW_results <- dplyr::bind_rows(consensus_list)
PW_DEG_all_EnIDs <- unique(all_PW_results$EnsemblID)
common_DEGs_ToS <- intersect(PW_DEG_all_EnIDs, gDE_ensemblid_list)

gene_frequency <- all_PW_results[
  all_PW_results$EnsemblID %in% common_DEGs_ToS, ] %>%
  dplyr::group_by(EnsemblID) %>%
  dplyr::summarise(Frequency = dplyr::n_distinct(Contrast), .groups = "drop")

PW_DEA_selected <- all_PW_results[
  all_PW_results$EnsemblID %in%
    gene_frequency$EnsemblID[gene_frequency$Frequency >= 2L], ]
PW_DEA_ensembls <- unique(PW_DEA_selected$EnsemblID)
PW_DEA_genes <- unique(PW_DEA_selected$Gene)

selection_summary <- c(union_pw = length(PW_DEG_all_EnIDs),
                       after_TvsN = length(common_DEGs_ToS),
                       candidates = length(PW_DEA_ensembls),
                       symbols = length(PW_DEA_genes))
print(selection_summary)
print(table(gene_frequency$Frequency))

saveRDS(list(EnsemblID = PW_DEA_ensembls,
             Gene = PW_DEA_genes,
             selected_results = PW_DEA_selected,
             gene_frequency = gene_frequency,
             selection_summary = selection_summary,
             tumour_normal_consensus = consensus_summary),
        out_path("section02_candidate_genes.rds"))
