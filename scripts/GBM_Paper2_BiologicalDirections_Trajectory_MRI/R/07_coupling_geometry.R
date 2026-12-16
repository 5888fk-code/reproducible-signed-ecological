# 07_discovery_coupling_geometry.R - Phase II-B: patient coupling matrices, consensus, sign consistency, stability
source("R/00_shared.R")
log_msg("START 07 coupling geometry")

score_store <- readRDS(file.path(ROOT, "06_discovery_spatial_reproducibility", "discovery_mechanism_scores.rds"))
mech_names <- colnames(score_store[[1]]$scores[["8"]])
patients <- unique(vapply(score_store, function(s) s$patient, character(1)))

# precompute kNN graphs per section (k=6) for neighborhood association
graphs <- lapply(score_store, function(s) {
  xy <- as.matrix(s$coords[, .(pxl_row, pxl_col)])
  build_knn_graph(xy, cfg$k_primary)
})

# ---- per-patient coupling matrices (zero-lag Spearman + neighborhood Spearman) ----
pat_mats <- list()   # zero-lag
pat_mats_nb <- list() # neighborhood
for (p in patients) {
  idx <- which(vapply(score_store, function(s) s$patient == p, logical(1)))
  # pool spots across the patient's sections
  Z <- do.call(rbind, lapply(idx, function(i) score_store[[i]]$scores[["8"]]))
  C0 <- cor(Z, method = "spearman")
  # neighborhood association: s_i(x) vs mean-neighbor s_j
  Zn <- do.call(rbind, lapply(idx, function(i) {
    A <- graphs[[i]]
    S <- score_store[[i]]$scores[["8"]]
    apply(S, 2, function(col) if (is.null(A)) col else as.vector(A %*% col))
  }))
  Cn <- cor(Z, Zn, method = "spearman")
  pat_mats[[p]] <- C0
  pat_mats_nb[[p]] <- Cn
}
saveRDS(pat_mats, file.path(ROOT, "07_discovery_coupling_geometry", "patient_coupling_matrices.rds"))
saveRDS(pat_mats_nb, file.path(ROOT, "07_discovery_coupling_geometry", "patient_neighborhood_coupling_matrices.rds"))

# ---- consensus (median over patients) and sign consistency ----
cons <- Reduce(`+`, lapply(pat_mats, function(M) M * 0 + 0)) # placeholder
arr <- array(unlist(pat_mats), dim = c(length(mech_names), length(mech_names), length(patients)),
             dimnames = list(mech_names, mech_names, patients))
cons_med <- apply(arr, c(1, 2), median)
cons_mean <- apply(arr, c(1, 2), mean)
cons_tab <- as.data.table(cons_med, keep.rownames = "mechanism_i")
fwrite(cons_tab, file.path(ROOT, "07_discovery_coupling_geometry", "consensus_coupling_matrix.tsv"), sep = "\t")

# sign consistency
pairs <- combn(mech_names, 2)
sign_rows <- list()
for (k in seq_len(ncol(pairs))) {
  i <- pairs[1, k]; j <- pairs[2, k]
  vals <- sapply(pat_mats, function(M) M[i, j])
  cons_sgn <- sign(cons_med[i, j])
  sc <- if (cons_sgn == 0) NA_real_ else mean(sign(vals) == cons_sgn, na.rm = TRUE)
  sign_rows[[k]] <- data.table(
    mechanism_i = i, mechanism_j = j,
    consensus_coupling = cons_med[i, j],
    mean_coupling = cons_mean[i, j],
    sign_consistency = sc,
    n_patients = length(vals)
  )
}
sign_tab <- rbindlist(sign_rows)
fwrite(sign_tab, file.path(ROOT, "07_discovery_coupling_geometry", "coupling_sign_consistency.tsv"), sep = "\t")

# ---- leave-one-patient-out stability ----
loo_rows <- list()
for (p in patients) {
  others <- setdiff(patients, p)
  arr_o <- arr[, , others, drop = FALSE]
  cons_o <- apply(arr_o, c(1, 2), median)
  rho <- cor(cons_med[upper.tri(cons_med)], cons_o[upper.tri(cons_o)], method = "spearman")
  maxdiff <- max(abs(cons_med - cons_o))
  loo_rows[[length(loo_rows) + 1]] <- data.table(
    left_out_patient = p,
    consensus_spearman_similarity = rho,
    max_abs_diff = maxdiff,
    n_sign_flips = sum(sign(cons_med[upper.tri(cons_med)]) != sign(cons_o[upper.tri(cons_o)]))
  )
}
loo_tab <- rbindlist(loo_rows)
fwrite(loo_tab, file.path(ROOT, "07_discovery_coupling_geometry", "loo_coupling_stability.tsv"), sep = "\t")

# ---- leave-one-discovery-source-out stability ----
sources <- c("GSE235672", "GSE237183", "GSE242352", "internal_discovery")
source_of <- vapply(patients, function(p) {
  cs <- unique(vapply(score_store, function(s) if (s$patient == p) s$cohort else NA_character_, character(1)))
  cs[!is.na(cs)][1]
}, character(1))
los_rows <- list()
for (src in sources) {
  keep <- patients[source_of != src]
  arr_o <- arr[, , keep, drop = FALSE]
  cons_o <- apply(arr_o, c(1, 2), median)
  rho <- cor(cons_med[upper.tri(cons_med)], cons_o[upper.tri(cons_o)], method = "spearman")
  los_rows[[length(los_rows) + 1]] <- data.table(
    left_out_source = src, n_patients_left = length(keep),
    consensus_spearman_similarity = rho,
    max_abs_diff = max(abs(cons_med - cons_o)),
    n_sign_flips = sum(sign(cons_med[upper.tri(cons_med)]) != sign(cons_o[upper.tri(cons_o)]))
  )
}
los_tab <- rbindlist(los_rows)
fwrite(los_tab, file.path(ROOT, "07_discovery_coupling_geometry", "leave_one_source_coupling_stability.tsv"), sep = "\t")

# ---- d=7/8/9 sensitivity of consensus coupling ----
sens_rows <- list()
for (dname in c("7", "8", "9")) {
  Zs <- lapply(score_store, function(s) s$scores[[dname]])
  arr_d <- array(NA_real_, dim = c(length(mech_names), length(mech_names), length(patients)),
                 dimnames = list(mech_names, mech_names, patients))
  for (pi in seq_along(patients)) {
    idx <- which(vapply(score_store, function(s) s$patient == patients[pi], logical(1)))
    Z <- do.call(rbind, Zs[idx])
    arr_d[, , pi] <- cor(Z, method = "spearman")
  }
  cons_d <- apply(arr_d, c(1, 2), median)
  rho <- cor(cons_med[upper.tri(cons_med)], cons_d[upper.tri(cons_d)], method = "spearman")
  sens_rows[[length(sens_rows) + 1]] <- data.table(
    d = as.integer(dname), consensus_spearman_similarity_vs_d8 = rho,
    max_abs_diff = max(abs(cons_med - cons_d)),
    n_sign_flips = sum(sign(cons_med[upper.tri(cons_med)]) != sign(cons_d[upper.tri(cons_d)]))
  )
}
sens_tab <- rbindlist(sens_rows)
fwrite(sens_tab, file.path(ROOT, "07_discovery_coupling_geometry", "coupling_d_sensitivity.tsv"), sep = "\t")

# ---- coupling strength null (permute mechanism labels, B=1000) ----
set_seed("coupling_null")
B <- cfg$B_coupling_null
null_strength <- numeric(B)
# observed mean absolute upper-tri consensus (zero-lag)
obs_strength <- mean(abs(cons_med[upper.tri(cons_med)]))
for (b in seq_len(B)) {
  arr_p <- arr
  for (pi in seq_along(patients)) {
    perm <- sample(mech_names)
    arr_p[, , pi] <- arr[perm, perm, pi]
  }
  cons_p <- apply(arr_p, c(1, 2), median)
  null_strength[b] <- mean(abs(cons_p[upper.tri(cons_p)]))
}
null_strength_tab <- data.table(
  replicate = seq_len(B), null_mean_abs_consensus_coupling = null_strength,
  observed_mean_abs_consensus_coupling = obs_strength
)
fwrite(null_strength_tab, file.path(ROOT, "13_nulls", "coupling_strength_null.tsv"), sep = "\t")
coupling_null_sum <- data.table(
  observed = obs_strength,
  null_q95 = q_null(null_strength, 0.95), null_q99 = q_null(null_strength, 0.99),
  empirical_P = p_emp(obs_strength, null_strength)
)
fwrite(coupling_null_sum, file.path(ROOT, "07_discovery_coupling_geometry", "coupling_strength_null_summary.tsv"), sep = "\t")
log_msg("COMPLETE 07: coupling geometry + stability + null")