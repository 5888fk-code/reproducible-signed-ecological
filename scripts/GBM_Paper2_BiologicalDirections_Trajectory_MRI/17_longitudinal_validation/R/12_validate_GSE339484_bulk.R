# 12_validate_GSE339484_bulk.R - validation B: independent bulk replication (eligible IDH-wt grade-4 pairs)
source("R/longitudinal_utils.R")
log_msg("START 12 validate GSE339484 bulk")
stopifnot(file.exists(file.path(LV, "10_freeze", "LONGITUDINAL_DISCOVERY_FREEZE.flag")))
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(org.Hs.eg.db))

counts_path <- file.path(LV, "05_GSE339484_bulk_validation", "counts", "GSE339484_counts_All_Samples.txt.gz")
counts <- fread(cmd = paste0("gzip -cd ", shQuote(counts_path)))
genes_ensg <- counts$tracking_id
count_mat <- as.matrix(counts[, -1])
rownames(count_mat) <- genes_ensg

# ENSG -> SYMBOL
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = genes_ensg, keytype = "ENSEMBL",
                             column = "SYMBOL", multiVals = "first")
keep <- !is.na(sym) & !duplicated(genes_ensg)
count_mat <- count_mat[keep, , drop = FALSE]
rownames(count_mat) <- sym[keep]
cat("mapped symbols:", nrow(count_mat), "/", length(genes_ensg), "\n")

# eligible samples
g339 <- fread(file.path(LV, "02_manifests", "GSE339484_sample_manifest.tsv"))
eligible <- g339[eligible == TRUE]
samples <- eligible$sample
count_mat <- count_mat[, samples, drop = FALSE]

# library-size-aware normalization: logCPM then label-blind robust z
libsize <- colSums(count_mat)
cpm <- sweep(count_mat, 2, libsize, "/") * 1e6
logcpm <- log2(cpm + 1)
Z <- t(apply(logcpm, 1, robust_z))
colnames(Z) <- colnames(logcpm)
Z[!is.finite(Z)] <- 0

a <- load_frozen_directions()
res <- score_mechanisms(Z, a$d8, rownames(Z))
S <- res$S
coverage <- setNames(res$coverage, colnames(a$d8))
interp <- data.table(mechanism = names(coverage), coverage = coverage)
fwrite(interp, file.path(LV, "13_validation_B_GSE339484", "B_mechanism_coverage.tsv"), sep = "\t")
log_msg("GSE339484 coverage: ", paste(names(coverage), round(coverage, 3), sep = "=", collapse = "; "))

# patient-level deltas (one pair per patient)
meta <- eligible[, .(patient, timepoint, sample)]
pri <- meta[timepoint == "primary"]; rec <- meta[timepoint == "recurrent"]
pats <- intersect(pri$patient, rec$patient)
delta_rows <- list()
for (p in pats) {
  s_pri <- as.numeric(S[, pri[patient == p]$sample])
  s_rec <- as.numeric(S[, rec[patient == p]$sample])
  d <- data.table(patient_id = paste0("B339_", p))
  dv <- setNames(s_rec - s_pri, mech_names)
  for (j in mech_names) d[[j]] <- as.numeric(dv[j])
  delta_rows[[length(delta_rows) + 1]] <- d
}
delta <- rbindlist(delta_rows)
setcolorder(delta, c("patient_id", mech_names))
D <- as.matrix(delta[, ..mech_names])
rownames(D) <- delta$patient_id

conc <- concentration(D)
t_star <- readRDS(file.path(LV, "10_freeze", "discovery_direction.rds"))$t_star
cohort_cos <- cos_sim(conc$r, t_star)
pat_cos <- apply(D, 1, function(dv) cos_sim(dv, t_star))
flip <- signflip_null(D, B_mc = 100000, seed_key = "gse339484_validation")
align_flip <- alignment_signflip_null(D, t_star, B_mc = 100000,
                                      seed_key = "gse339484_validation")
fwrite(delta, file.path(LV, "13_validation_B_GSE339484", "B_patient_transition_vectors.tsv"), sep = "\t")
fwrite(data.table(patient_id = names(pat_cos), alignment_with_tstar = pat_cos),
       file.path(LV, "13_validation_B_GSE339484", "B_patient_alignments.tsv"), sep = "\t")
B_res <- data.table(
  n_patients = nrow(D), R = conc$R,
  cohort_alignment = cohort_cos,
  median_patient_alignment = median(pat_cos),
  frac_patients_aligned_positive = mean(pat_cos > 0),
  concentration_signflip_P = flip$P,
  concentration_null_q95 = q_null(flip$R_null, 0.95),
  concentration_null_q99 = q_null(flip$R_null, 0.99),
  alignment_signflip_P = align_flip$P,
  alignment_null_q95 = q_null(align_flip$alignment_null, 0.95),
  alignment_null_q99 = q_null(align_flip$alignment_null, 0.99),
  alignment_n_configurations = align_flip$B
)
fwrite(B_res, file.path(LV, "13_validation_B_GSE339484", "B_validation_results.tsv"), sep = "\t")
log_msg("GSE339484: R=", round(conc$R, 4), " cohort alignment=", round(cohort_cos, 3),
        " median patient alignment=", round(median(pat_cos), 3),
        " frac>0=", round(mean(pat_cos > 0), 3),
        " concentration P=", round(flip$P, 4),
        " alignment P=", round(align_flip$P, 4))
audit_log("12_validate_GSE339484_bulk", "GSE339484", "validation", n_patients = nrow(D),
          n_pairs = nrow(D), mechanism_coverage = paste(round(coverage, 3), collapse = ","), status = "PASS",
          notes = paste0("cohort_cos=", round(cohort_cos, 3),
                         " alignment_P=", round(align_flip$P, 4),
                         " concentration_P=", round(flip$P, 4)))
