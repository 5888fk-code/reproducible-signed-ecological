# 19_validate_GLASS_bulk.R - GLASS bulk validation: scores, deltas, alignment to frozen t*
source("R/longitudinal_utils.R")
log_msg("START 19 validate GLASS bulk")
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(org.Hs.eg.db))

glass_pairs <- readRDS(file.path(LV, "14_validation_C_GLASS", "GLASS_pairs.rds"))
expr_path <- file.path(LV, "06_GLASS_bulk_validation", "expression", "transcript_count_matrix_all_samples.tsv.gz")

# read only needed aliquot columns (header + chosen pairs)
hdr <- fread(cmd = paste0("gzip -cd ", shQuote(expr_path)), nrows = 0)
need_cols <- unique(c(glass_pairs$aliquot_pri, glass_pairs$aliquot_rec))
keep_cols <- intersect(need_cols, names(hdr)[-(1:2)])
miss <- setdiff(need_cols, keep_cols)
if (length(miss) > 0) {
  glass_pairs <- glass_pairs[aliquot_pri %in% keep_cols & aliquot_rec %in% keep_cols]
  log_msg("dropped pairs missing expression aliquots: ", length(miss))
}
fwrite(glass_pairs, file.path(LV, "14_validation_C_GLASS", "GLASS_eligible_pairs.tsv"), sep = "\t")

sel <- c("target_id", "length", keep_cols)
counts <- fread(cmd = paste0("gzip -cd ", shQuote(expr_path)), select = sel)
tx <- counts$target_id
count_mat <- as.matrix(counts[, -c(1, 2), with = FALSE])
rownames(count_mat) <- tx

# ENST -> SYMBOL (aggregate transcripts to genes by sum)
bm_path <- file.path(LV, "14_validation_C_GLASS", "ENST_to_SYMBOL_biomart.rds")
if (file.exists(bm_path)) {
  map_all <- readRDS(bm_path)
  map_all <- map_all[!duplicated(map_all$ensembl_transcript_id), ]
  sym <- setNames(map_all$hgnc_symbol, map_all$ensembl_transcript_id)
} else {
  sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = tx, keytype = "ENSEMBLTRANS",
                               column = "SYMBOL", multiVals = "first")
}
keep <- !is.na(sym[tx])
g_mat <- rowsum(count_mat[keep, , drop = FALSE], group = sym[tx][keep])
cat("genes after aggregation:", nrow(g_mat), "\n")

# library-size normalization (logCPM; GLASS counts, within-patient paired inference)
libsize <- colSums(g_mat)
cpm <- sweep(g_mat, 2, libsize, "/") * 1e6
logcpm <- log2(cpm + 1)
Z <- t(apply(logcpm, 1, robust_z))
colnames(Z) <- colnames(logcpm)
Z[!is.finite(Z)] <- 0

a <- load_frozen_directions()
res <- score_mechanisms(Z, a$d8, rownames(Z))
S <- res$S
coverage <- setNames(res$coverage, colnames(a$d8))
fwrite(data.table(mechanism = names(coverage), coverage = coverage),
       file.path(LV, "14_validation_C_GLASS", "C_mechanism_coverage.tsv"), sep = "\t")
log_msg("GLASS coverage: ", paste(names(coverage), round(coverage, 3), sep = "=", collapse = "; "))

# patient deltas
delta_rows <- list()
for (i in seq_len(nrow(glass_pairs))) {
  gpr <- glass_pairs[i]
  s_pri <- as.numeric(S[, gpr$aliquot_pri])
  s_rec <- as.numeric(S[, gpr$aliquot_rec])
  d <- data.table(patient_id = gpr$patient_id)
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
flip <- signflip_null(D, B_mc = 100000, seed_key = "glass_validation")
align_flip <- alignment_signflip_null(D, t_star, B_mc = 100000,
                                      seed_key = "glass_validation")
fwrite(delta, file.path(LV, "14_validation_C_GLASS", "C_patient_transition_vectors.tsv"), sep = "\t")
fwrite(data.table(patient_id = names(pat_cos), alignment_with_tstar = pat_cos),
       file.path(LV, "14_validation_C_GLASS", "C_patient_alignments.tsv"), sep = "\t")
C_res <- data.table(
  n_patients = nrow(D), R = conc$R, cohort_alignment = cohort_cos,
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
fwrite(C_res, file.path(LV, "14_validation_C_GLASS", "C_validation_results.tsv"), sep = "\t")
log_msg("GLASS: R=", round(conc$R, 4), " cohort alignment=", round(cohort_cos, 3),
        " median patient alignment=", round(median(pat_cos), 3),
        " frac>0=", round(mean(pat_cos > 0), 3),
        " concentration P=", round(flip$P, 4),
        " alignment P=", round(align_flip$P, 4))
audit_log("19_validate_GLASS_bulk", "GLASS", "validation", n_patients = nrow(D), n_pairs = nrow(D),
          mechanism_coverage = paste(round(coverage, 3), collapse = ","), status = "PASS",
          notes = paste0("cohort_cos=", round(cohort_cos, 3),
                         " alignment_P=", round(align_flip$P, 4),
                         " concentration_P=", round(flip$P, 4)))
