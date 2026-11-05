# =============================================================================
# SECTION 01 - project inputs
# =============================================================================
#
# Reads the sample metadata, the published CMS catalogue (Synapse
# syn4978511) and the three count matrices that the differential-expression
# pipelines use.
# 
# The four GTEx samples with protocol anomalies reported by Chen & MacDonald
# (2022) are removed here, so all three pipelines see the same 601 samples.
#
# -----------------------------------------------------------------------------
# Requires : Data/ (see data-raw/manifest.csv)
# Produces : metadata, metadata_f, CMS_df, CMS_df_TCGA, TOIL_expression,
#            a_CRC_normal_expected_counts_f, gtex_counts, tumour_counts
# -----------------------------------------------------------------------------
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))
source(file.path(PROJECT_ROOT, "R", "00_packages.R"))


# -----------------------------------------------------------------------------
# 1.1  Sample metadata and the published CMS catalogue
# -----------------------------------------------------------------------------
metadata <- read.csv(data_path("meta_CRC_Normal_samples_CMS.csv"),
  row.names = 1, header = TRUE)
print(dim(metadata))

## Published CMS labels: Synapse syn4978511
CMS_df      <- read.csv(data_path("cms_labels_public_all.txt"),
                        sep = "\t", header = TRUE)
dataset_col <- names(CMS_df)[tolower(names(CMS_df)) == "dataset"]
stopifnot(length(dataset_col) == 1L)
CMS_df_TCGA <- CMS_df[tolower(trimws(as.character(CMS_df[[dataset_col]]))) == "tcga", ]
stopifnot(nrow(CMS_df_TCGA) > 0L)
print(dim(CMS_df)); print(dim(CMS_df_TCGA))

# -----------------------------------------------------------------------------
# 1.2  Toil expected counts, back-transformed to integers
# -----------------------------------------------------------------------------
TOIL_expression <- as.data.frame(
  vroom::vroom(data_path("TcgaTargetGtex_gene_expected_count.txt"),
        delim = "\t", col_names = TRUE))
rownames(TOIL_expression) <- TOIL_expression$sample
TOIL_expression <- TOIL_expression[, -1]

colnames(TOIL_expression) <- gsub("-", "_", colnames(TOIL_expression))
colnames(TOIL_expression) <- sub("_01$", "", colnames(TOIL_expression))

CRC_normal_expected_counts <- TOIL_expression[, colnames(TOIL_expression) %in% rownames(metadata)]

## Toil values are log2(counts + 1); back-transform and round to integers
a_CRC_normal_expected_counts <- round(2^CRC_normal_expected_counts - 1, 0)
print(dim(a_CRC_normal_expected_counts))

# -----------------------------------------------------------------------------
# 1.3  Remove the four GTEx protocol anomalies
# -----------------------------------------------------------------------------
## Four GTEx samples with protocol anomalies reported by Chen & MacDonald (2022).
## Removed from every pipeline, so all three see the same 601 samples.
anomalies <- c("GTEX_WFON_1426_SM_5CHT1", "GTEX_SUCS_1026_SM_5CHTC",
               "GTEX_WFG8_1726_SM_5CHTE", "GTEX_WFG8_1526_SM_5CHSI")

a_CRC_normal_expected_counts_f <- a_CRC_normal_expected_counts[
  , !(colnames(a_CRC_normal_expected_counts) %in% anomalies)]
metadata_f <- metadata[!rownames(metadata) %in% anomalies, ]

stopifnot(ncol(a_CRC_normal_expected_counts_f) == 601)
print(setdiff(rownames(metadata_f), colnames(a_CRC_normal_expected_counts_f)))

# -----------------------------------------------------------------------------
# 1.4  Raw counts for the second and third differential-expression pipelines
# -----------------------------------------------------------------------------
gtex_counts <- read.csv(data_path("GTEX_CRC_raw_counts.csv"),
                        row.names = 1, header = TRUE) %>%
  dplyr::select(-gene_id, -gene_name)
colnames(gtex_counts) <- gsub("\\.", "_", colnames(gtex_counts))
colnames(gtex_counts) <- gsub("_1$", "", colnames(gtex_counts))

tumour_counts <- read.csv(data_path("TCGA_CRC_raw_counts.csv"),
                          row.names = 1, header = TRUE)

## strip Ensembl version suffixes from both
rownames(tumour_counts) <- gsub("\\.\\d+$", "", rownames(tumour_counts))
rownames(gtex_counts)   <- gsub("\\.\\d+$", "", rownames(gtex_counts))

print(dim(gtex_counts)); print(dim(tumour_counts))
