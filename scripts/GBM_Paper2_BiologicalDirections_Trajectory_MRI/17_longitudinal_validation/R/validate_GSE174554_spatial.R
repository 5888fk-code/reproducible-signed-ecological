# validate_GSE174554_spatial.R - external spatial validation A: mechanism coverage + pairing-unresolved endpoints
source("R/longitudinal_utils.R")
log_msg("START GSE174554 spatial validation")
stopifnot(file.exists(file.path(LV, "10_freeze", "LONGITUDINAL_DISCOVERY_FREEZE.flag")))

matrix_path <- file.path(LV, "04_GSE174554_external", "spatial", "GSE174554_Spatial_transcriptomic_matrix.txt.gz")
# The first line contains 118 quoted sample names and intentionally has no
# leading gene-column label. Parse it separately, then read gene rows.
con <- gzfile(matrix_path, open = "rt")
header_line <- readLines(con, n = 1L, warn = FALSE)
close(con)
sample_names <- scan(text = header_line, what = character(), quiet = TRUE)
M <- fread(matrix_path, sep = " ", quote = "\"", header = FALSE, skip = 1L)
stopifnot(ncol(M) == length(sample_names) + 1L)
setnames(M, c("gene", sample_names))
genes <- M$gene
Z <- as.matrix(M[, -1, with = FALSE])
rownames(Z) <- genes
colnames(Z) <- sample_names
cat("spatial matrix:", nrow(Z), "genes x", ncol(Z), "samples\n")

# Derive slide and within-slide region index from the deposited sample names.
samples_meta <- data.table(
  sample = sample_names,
  slide = sub("_[0-9]+$", "", sample_names),
  region_index = as.integer(sub("^.*_([0-9]+)$", "\\1", sample_names))
)
stopifnot(!anyDuplicated(samples_meta$sample), uniqueN(samples_meta$slide) == 10L)
# label-blind robust z
Zr <- t(apply(Z, 1, robust_z))
colnames(Zr) <- colnames(Z)
Zr[!is.finite(Zr)] <- 0

a <- load_frozen_directions()
res <- score_mechanisms(Zr, a$d8, rownames(Zr))
S <- res$S
coverage <- setNames(res$coverage, colnames(a$d8))
interp <- data.table(mechanism = names(coverage), coverage = coverage)
interp[, status := ifelse(coverage >= 0.80, "PRIMARY_INTERPRETABLE",
                          ifelse(coverage >= 0.60, "SENSITIVITY_ONLY", "NOT_INTERPRETABLE"))]
fwrite(interp, file.path(LV, "12_validation_A_GSE174554_spatial", "A_mechanism_coverage.tsv"), sep = "\t")
fwrite(samples_meta, file.path(LV, "12_validation_A_GSE174554_spatial", "A_sample_slide_metadata.tsv"), sep = "\t")
log_msg("GSE174554 spatial coverage: ", paste(names(coverage), round(coverage, 3), sep = "=", collapse = "; "))

pairing_status <- fread(file.path(LV, "02_manifests", "GSE174554_pairing_status.tsv"))
fwrite(pairing_status, file.path(LV, "12_validation_A_GSE174554_spatial", "A_pairing_status.tsv"), sep = "\t")
A_res <- data.table(
  status = ifelse(sum(interp$status == "PRIMARY_INTERPRETABLE") >= 4, "COVERAGE_OK", "COVERAGE_INSUFFICIENT"),
  n_mechanisms_primary_interpretable = sum(interp$status == "PRIMARY_INTERPRETABLE"),
  pairing_status = pairing_status$pairing_status[1],
  longitudinal_endpoints = "NOT_EVALUABLE_PAIRING_UNRESOLVED"
)
fwrite(A_res, file.path(LV, "12_validation_A_GSE174554_spatial", "A_validation_results.tsv"), sep = "\t")
log_msg("GSE174554 spatial: coverage evaluated; longitudinal endpoints NOT EVALUABLE (pairing unresolved from metadata; not inferred from expression)")
audit_log("validate_GSE174554_spatial", "GSE174554", "validation", status = "PASS",
          mechanism_coverage = paste(round(coverage, 3), collapse = ","),
          notes = "sample names and slide IDs parsed from deposited header; pairing unresolved -> longitudinal endpoints not evaluated")
