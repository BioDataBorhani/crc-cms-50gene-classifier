# =============================================================================
# tools/export_model.R - publish the deployed classifier and its features
# =============================================================================
#
# Section 4.7 writes the model to out/models/; this script copies it and the
# 50-gene list into a flat, citable form for deposit. It previously read from
# out/ while Section 04 wrote to results/models/, so it could never find them.
# See DISCREPANCIES.md, item 10.
# =============================================================================

source(file.path(Sys.getenv("CRC_ROOT", getwd()), "R", "00_config.R"))

model_file <- model_path("final_train_model_z_50.rds")
genes_file <- model_path("model_genes.rds")

stopifnot(file.exists(model_file), file.exists(genes_file))

model <- readRDS(model_file)
genes <- readRDS(genes_file)

stopifnot(length(genes) == N_SIGNATURE_GENES, !anyDuplicated(genes))

saveRDS(model, model_path("deployed_classifier.rds"))
write.csv(data.frame(EnsemblID = genes),
          model_path("50_gene_signature.csv"), row.names = FALSE)

cat("Exported the deployed classifier and its", length(genes),
    "features to", MODEL_DIR, "\n")
