# geometry_constraint_test.R - L4: signed-Laplacian energy + edge compatibility vs mechanism-label permutation null
source("R/longitudinal_utils.R")
log_msg("START geometry constraint test (L4)")

W <- load_frozen_coupling()
Ls <- diag(colSums(abs(W))) - W

# collect patient delta vectors from cohorts with resolved pairing
cohorts <- list()
B_res <- fread(file.path(LV, "13_validation_B_GSE339484", "B_patient_transition_vectors.tsv"))
G_res <- fread(file.path(LV, "14_validation_C_GLASS", "C_patient_transition_vectors.tsv"))
DB <- as.matrix(B_res[, ..mech_names]); rownames(DB) <- B_res$patient_id
DG <- as.matrix(G_res[, ..mech_names]); rownames(DG) <- G_res$patient_id
cohorts[["GSE339484"]] <- list(D = DB, n = nrow(B_res))
cohorts[["GLASS"]] <- list(D = DG, n = nrow(G_res))

set.seed(as.numeric(seeds$geometry_label_perm) %% .Machine$integer.max)
B_perm <- 10000

out <- list()
null_out <- list()
patient_out <- list()
for (cn in names(cohorts)) {
  D <- cohorts[[cn]]$D
  Q_obs <- apply(D, 1, function(dv) signed_laplacian_Q(W, dv))
  K_obs <- apply(D, 1, function(dv) edge_compatibility(W, dv))
  # label-permutation null: permute mechanism labels per patient (destroy geometry, preserve marginals)
  Q_null <- numeric(B_perm); K_null <- numeric(B_perm)
  for (b in seq_len(B_perm)) {
    Dp <- D
    for (i in seq_len(nrow(Dp))) Dp[i, ] <- sample(Dp[i, ])
    Q_null[b] <- median(apply(Dp, 1, function(dv) signed_laplacian_Q(W, dv)))
    K_null[b] <- median(apply(Dp, 1, function(dv) edge_compatibility(W, dv)))
  }
  Q_med <- median(Q_obs); K_med <- median(K_obs)
  P_Q <- p_emp_le(Q_med, Q_null)
  P_K <- p_emp_ge(K_med, K_null)
  null_out[[cn]] <- data.table(cohort = cn, replicate = seq_len(B_perm),
                               Q_null = Q_null, K_null = K_null)
  patient_out[[cn]] <- data.table(cohort = cn,
                                  patient_id = rownames(D),
                                  Q_observed = Q_obs, K_observed = K_obs)
  out[[cn]] <- data.table(
    cohort = cn, n_patients = nrow(D),
    Q_observed_median = Q_med, Q_null_median = median(Q_null),
    Q_null_q05 = q_null(Q_null, 0.05), Q_null_q95 = q_null(Q_null, 0.95), P_Q_lower = P_Q,
    K_observed_median = K_med, K_null_median = median(K_null),
    K_null_q95 = q_null(K_null, 0.95), P_K_upper = P_K,
    frac_K_positive = mean(K_obs > 0)
  )
  log_msg(cn, ": Q_med=", round(Q_med, 3), " P_Q=", round(P_Q, 4),
          " K_med=", round(K_med, 3), " P_K=", round(P_K, 4), " fracK>0=", round(mean(K_obs > 0), 3))
}
res_tab <- rbindlist(out)
fwrite(res_tab, file.path(LV, "16_geometry_constraint", "signed_laplacian_results.tsv"), sep = "\t")
fwrite(rbindlist(null_out), file.path(LV, "16_geometry_constraint", "signed_laplacian_null_distributions.tsv"), sep = "\t")
fwrite(rbindlist(patient_out), file.path(LV, "16_geometry_constraint", "signed_laplacian_patient_metrics.tsv"), sep = "\t")
saveRDS(list(W = W, Ls = Ls, cohorts = cohorts), file.path(LV, "16_geometry_constraint", "geometry_test.rds"))
audit_log("geometry_constraint_test", "GSE339484+GLASS", "geometry", status = "PASS",
          notes = paste(paste(res_tab$cohort, "Qmed", round(res_tab$Q_observed_median, 3), "P_Q", round(res_tab$P_Q_lower, 4), sep = "="), collapse = "; "))
