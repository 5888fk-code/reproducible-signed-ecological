# CARE retrospective all-nuclei bridge. Phase-specific data and scoring are kept
# separate from the annotation-dependent composition analysis.
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
}
out <- "Paper2_CARE_Validation_20261110"
result_root <- file.path(out, "results", "raw_bridge_first_recurrence")
result <- result_root
dir.create(result_root, recursive = TRUE, showWarnings = FALSE)
frozen <- "GBM_Paper2_BiologicalDirections_Trajectory_MRI"
care <- "../input_resources/care_bulk"
raw_dir <- "../input_resources/care_counts"
read_tsv <- function(p) read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, f) {
  write.table(x, file.path(result, f), sep = "\t", row.names = FALSE, quote = FALSE)
}

pairs <- read_tsv(file.path(care, "tables/E0_SAMPLE_PAIR_AUDIT.tsv"))
pairs <- pairs[pairs$include, ]
rownames(pairs) <- NULL
audit <- read_tsv(file.path(out, "results/preflight/pair_and_barcode_audit.tsv"))
stopifnot(identical(pairs$patient_id, audit$patient_id),
          identical(pairs$primary_sample_id, audit$primary_gsm),
          identical(pairs$recurrent_sample_id, audit$recurrent_gsm))
pairs <- pairs[audit$include_all_first, ]
audit <- audit[audit$include_all_first, ]
samples <- c(pairs$primary_sample_id, pairs$recurrent_sample_id)
stopifnot(nrow(pairs) == 52L, !anyDuplicated(pairs$patient_id), !anyDuplicated(samples))

pb_obj <- readRDS(file.path(care, "data/CARE_GSE274546/CARE_pseudobulk.rds"))
pb <- pb_obj$pb
nuclei <- setNames(pb_obj$nuclei$n_nuclei, pb_obj$nuclei$sample_id)
stopifnot(!anyDuplicated(names(nuclei)),
          identical(unname(nuclei[samples]), c(pairs$n_nuclei_primary, pairs$n_nuclei_recurrent)))
available <- setNames(list.files(raw_dir, pattern = "_umi_counts\\.RDS\\.gz$"),
                      sub("_.*", "", list.files(raw_dir, pattern = "_umi_counts\\.RDS\\.gz$")))
stopifnot(!anyDuplicated(names(available)), !anyDuplicated(colnames(pb)),
          !anyDuplicated(rownames(pb)), all(samples %in% colnames(pb)))
write_tsv(data.frame(patient_id = pairs$patient_id, primary = pairs$primary_sample_id,
                     recurrence = pairs$recurrent_sample_id,
                     raw_primary = unname(available[pairs$primary_sample_id]),
                     raw_recurrence = unname(available[pairs$recurrent_sample_id]),
                     nuclei_primary = pairs$n_nuclei_primary,
                     nuclei_recurrence = pairs$n_nuclei_recurrent,
                     raw_files_present = samples[seq_len(nrow(pairs))] %in% names(available) &
                       pairs$recurrent_sample_id %in% names(available),
                     provenance = pairs$idh_status),
          "pair_file_audit.tsv")
stopifnot(all(samples %in% names(available)))

A <- readRDS(file.path(frozen, "02_freeze/anchored_mechanism_directions.rds"))[["8"]]
order <- c("VASCULAR", "HYPOXIA", "IMMUNE", "ECM", "NEURAL", "REACTIVE")
stopifnot(identical(colnames(A), order))
W_table <- read_tsv(file.path(frozen, "07_discovery_coupling_geometry/consensus_coupling_matrix.tsv"))
W <- as.matrix(W_table[, -1])
rownames(W) <- W_table[[1L]]
W <- W[order, order]
stopifnot(isSymmetric(unname(W), tol = 1e-12), all(is.finite(W)))
L <- diag(colSums(abs(W))) - W

primary <- seq_len(nrow(pairs))
recurrent <- primary + nrow(pairs)
calibration_primary <- primary[audit$include_no_known_GLASS_overlap]
stopifnot(length(calibration_primary) == 42L)
counts <- pb[, samples, drop = FALSE]
stopifnot(all(is.finite(counts)), all(counts >= 0), all(colSums(counts) > 0))
genes <- intersect(rownames(A), rownames(counts))
log_cpm <- log2(sweep(counts[genes, , drop = FALSE], 2L, colSums(counts), "/") * 1e6 + 1)
# Match Paper 2 robust_z, with the protocol's CARE primary-only calibration.
center <- apply(log_cpm[, calibration_primary, drop = FALSE], 1L, median)
scale0 <- apply(log_cpm[, calibration_primary, drop = FALSE], 1L, mad)
fallback <- !is.finite(scale0) | scale0 == 0
scale0[fallback] <- apply(log_cpm[fallback, calibration_primary, drop = FALSE], 1L, sd)
effective <- is.finite(scale0) & scale0 > 0
coverage <- colSums(abs(A[genes[effective], , drop = FALSE])) / colSums(abs(A))
write_tsv(data.frame(program = order, gene_id_weight_coverage =
                       colSums(abs(A[genes, , drop = FALSE])) / colSums(abs(A)),
                     effective_primary_weight_coverage = unname(coverage),
                     gene_id_matches = length(genes), effective_genes = sum(effective)),
          "gene_weight_coverage.tsv")
write_tsv(data.frame(gene = genes, primary_median = center,
                     scale = 1.4826 * scale0, effective = effective,
                     primary_zeros = rowSums(counts[genes, calibration_primary, drop = FALSE] == 0),
                     recurrence_zeros = rowSums(counts[genes, recurrent, drop = FALSE] == 0)),
          "calibration.tsv")
write_tsv(data.frame(primary_sample_id = samples[calibration_primary]), "calibration_samples.tsv")
stopifnot(all(coverage >= 0.80))

Z <- sweep(sweep(log_cpm[effective, , drop = FALSE], 1L, center[effective], "-"),
           1L, 1.4826 * scale0[effective], "/")
A_keep <- A[genes[effective], , drop = FALSE]
scores <- t(sweep(crossprod(A_keep, Z), 1L, colSums(abs(A_keep)), "/"))
delta <- unname(scores[recurrent, , drop = FALSE] - scores[primary, , drop = FALSE])
colnames(delta) <- order
stopifnot(all(rowSums(delta^2) > 0))

Q <- function(x) rowSums((x %*% L) * x) / rowSums(x^2)
edges <- upper.tri(W)
K <- function(x) {
  out <- numeric(nrow(x))
  for (j in seq_len(ncol(x) - 1L)) {
    for (k in (j + 1L):ncol(x)) out <- out + W[j, k] * sign(x[, j] * x[, k])
  }
  out / sum(abs(W[edges]))
}
run_bridge <- function(keep, cohort) {
  result <- file.path(result_root, cohort)
  dir.create(result, showWarnings = FALSE)
  save_table <- function(x, f) {
    write.table(x, file.path(result, f), sep = "\t", row.names = FALSE, quote = FALSE)
  }
  x <- delta[keep, , drop = FALSE]
  q_obs <- Q(x)
  k_obs <- K(x)
  set.seed(20261110)
  B <- 10000L
  null <- t(replicate(B, {
    shuffled <- t(apply(x, 1L, sample))
    c(Q = median(Q(shuffled)), K = median(K(shuffled)))
  }))
  set.seed(20261110)
  ci <- function(v) {
    quantile(replicate(5000L, median(sample(v, replace = TRUE))), c(.025, .975), names = FALSE)
  }
  q_ci <- ci(q_obs)
  k_ci <- ci(k_obs)
  save_table(data.frame(patient_id = pairs$patient_id[keep], center = audit$center[keep],
                        x, Q = q_obs, K = k_obs), "patient_deltas.tsv")
  save_table(data.frame(draw = seq_len(B), null), "original_L4_label_null.tsv")
  data.frame(
    cohort, endpoint = c("Q (lower is more compatible)", "K (higher is more compatible)"),
    patients = nrow(x), observed_median = c(median(q_obs), median(k_obs)),
    ci_low = c(q_ci[1L], k_ci[1L]), ci_high = c(q_ci[2L], k_ci[2L]),
    null_median = apply(null, 2L, median),
    permutation_p = c((1 + sum(null[, "Q"] <= median(q_obs))) / (B + 1),
                      (1 + sum(null[, "K"] >= median(k_obs))) / (B + 1)),
    null_replicates = B, K_positive_patients = sum(k_obs > 0), row.names = NULL
  )
}
write_tsv(data.frame(patient_id = pairs$patient_id,
                     phase = rep(c("primary", "first_recurrence"), each = nrow(pairs)),
                     sample_id = samples, scores), "paired_scores.tsv")
summary <- rbind(run_bridge(audit$include_no_known_GLASS_overlap, "no_known_GLASS_overlap"),
                 run_bridge(rep(TRUE, nrow(audit)), "all_first_recurrences"))
write_tsv(summary, "raw_bridge_summary.tsv")
print(summary, row.names = FALSE)
cat("Effective coverage:", paste(sprintf("%s=%.6f", order, coverage), collapse = ", "), "\n")
