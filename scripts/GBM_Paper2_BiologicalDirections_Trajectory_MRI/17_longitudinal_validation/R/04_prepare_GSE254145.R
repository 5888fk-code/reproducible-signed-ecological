# 04_prepare_GSE254145.R - load normalized GeoMx WTA matrix (label-blind robust z), sample metadata
source("R/longitudinal_utils.R")
log_msg("START 04 prepare GSE254145")
suppressPackageStartupMessages(library(openxlsx))

g254 <- file.path(LV, "03_GSE254145_spatial_discovery", "raw_download")
norm_xlsx <- file.path(g254, "GSE254145_SpatialTranscriptomics_normalized_log2_cpm.xlsx")

meta <- fread(file.path(LV, "02_manifests", "GSE254145_sample_manifest.tsv"))
samples <- meta$sample
stopifnot(any(grepl("primary", samples)), any(grepl("recurrent", samples)))

# read full matrix: rows = genes, cols = samples
dt <- read.xlsx(norm_xlsx, sheet = 1, colNames = TRUE)
genes <- dt[[1]]
dt_mat <- as.matrix(dt[, -1])
rownames(dt_mat) <- genes
colnames(dt_mat) <- names(dt)[-1]
cat("matrix dims:", dim(dt_mat), "\n")
# ensure column order matches manifest
dt_mat <- dt_mat[, samples]

# label-blind robust z-scaling per gene
Z <- t(apply(dt_mat, 1, robust_z))
colnames(Z) <- colnames(dt_mat)
Z[!is.finite(Z)] <- 0

saveRDS(list(Z = Z, genes = rownames(Z), samples = samples, meta = meta),
        file.path(LV, "11_discovery_results", "GSE254145_prepared.rds"))
log_msg("GSE254145 prepared: ", nrow(Z), " genes x ", ncol(Z), " AOIs; label-blind robust z applied")
audit_log("04_prepare_GSE254145", "GSE254145", "prepare", n_patients = uniqueN(meta$patient),
          output_path = "11_discovery_results/GSE254145_prepared.rds", status = "PASS")