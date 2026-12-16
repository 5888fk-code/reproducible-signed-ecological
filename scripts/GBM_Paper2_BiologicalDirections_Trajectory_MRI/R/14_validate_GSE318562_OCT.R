# 14_validate_GSE318562_OCT.R - External validation B primary (OCT)
source("R/validation_utils.R")
suppressPackageStartupMessages({ library(igraph); library(princurve) })
log_msg("START 14 validation B OCT primary")
stopifnot(file.exists(file.path(ROOT, "02_freeze", "VALIDATION_A_FROZEN.flag")))

elig <- fread(file.path(ROOT, "data", "03_backbone", "eligible_genes_200.tsv"))$gene
f0tab <- fread(file.path(ROOT, "data", "03_backbone", "F0_frozen_loadings.tsv"))
v_frozen <- setNames(f0tab$F0_loading, f0tab$gene)
a_list <- readRDS(file.path(ROOT, "02_freeze", "anchored_mechanism_directions.rds"))
mech_names <- colnames(a_list[["8"]])
outdir <- file.path(ROOT, "10_validation_B_GSE318562")

# ---- ingest OCT (13 sections, primary role only) ----
secs_all <- load_validation_sections(file.path(ROOT, "data", "06_validation_B", "OCT_sections.rds"))
oct_man <- fread(file.path(ROOT, "01_manifests", "validation_B_OCT_manifest.tsv"))
secs <- secs_all[names(secs_all) %in% oct_man$gsm]
pre <- preprocess_validation(secs, elig, v_frozen, a_list, NULL, NULL, cfg$coverage_common_genes_min)
saveRDS(pre, file.path(outdir, "OCT_preprocessed.rds"))

cov_rows <- lapply(names(pre), function(nm) data.table(section = nm, patient = pre[[nm]]$patient_id,
                                                       n_genes_common = pre[[nm]]$n_genes_common,
                                                       coverage_frac = pre[[nm]]$coverage_frac))
cov_tab <- rbindlist(cov_rows)
fwrite(cov_tab, file.path(outdir, "B1_mechanism_coverage.tsv"), sep = "\t")
log_msg("B1 coverage: min/median =", round(min(cov_tab$coverage_frac), 3), "/", round(median(cov_tab$coverage_frac), 3))

# ---- B1/B4 spatiality ----
sp <- validation_spatial_metrics(pre)
fwrite(sp, file.path(outdir, "B1_spatial_metrics_section.tsv"), sep = "\t")
pat_sp <- sp[, .(patient_Moran = mean(Moran_k6, na.rm = TRUE), n_sections = .N), by = .(patient_id, mechanism)]
fwrite(pat_sp, file.path(outdir, "B4_spatial_metrics_patient.tsv"), sep = "\t")
b1_sum <- pat_sp[, .(n_patients = .N, median_patient_Moran = median(patient_Moran, na.rm = TRUE),
                     frac_positive = mean(patient_Moran > 0, na.rm = TRUE)), by = mechanism]
fwrite(b1_sum, file.path(outdir, "B1_spatial_reproducibility_summary.tsv"), sep = "\t")
log_msg("B1 spatiality:", paste(b1_sum$mechanism, round(b1_sum$frac_positive, 2), sep = "=", collapse = "; "))

set_seed("validation_B_null")
B <- cfg$B_validation_B_null
graphs <- lapply(pre, function(s) {
  xy <- as.matrix(s$coords[, .(pxl_row, pxl_col)])
  build_knn_graph(xy, cfg$k_primary)
})
sec_meta <- data.table(section = names(pre), patient = vapply(pre, function(s) s$patient_id, character(1)))
null_rows <- list()
for (j in mech_names) {
  null_med <- numeric(B)
  for (b in seq_len(B)) {
    pb <- vapply(names(pre), function(nm) morans_I(sample(pre[[nm]]$scores[["8"]][, j]), graphs[[nm]]), numeric(1))
    pdat <- data.table(patient = sec_meta$patient, m = pb)[, .(pm = mean(m, na.rm = TRUE)), by = patient]
    null_med[b] <- median(pdat$pm, na.rm = TRUE)
  }
  obs <- b1_sum[mechanism == j]$median_patient_Moran
  null_rows[[j]] <- data.table(mechanism = j, observed = obs,
                               null_q95 = q_null(null_med, 0.95), null_q99 = q_null(null_med, 0.99),
                               empirical_P = p_emp(obs, null_med))
}
b1_null <- rbindlist(null_rows)
fwrite(b1_null, file.path(outdir, "B1_spatial_null_summary.tsv"), sep = "\t")

# ---- B2 coupling similarity + null ----
mats_val <- validation_coupling(pre)
discovery_pat_mats <- readRDS(file.path(ROOT, "07_discovery_coupling_geometry", "patient_coupling_matrices.rds"))
sim <- coupling_similarity_to(mats_val, discovery_pat_mats, mech_names)
arr_v <- array(unlist(mats_val), dim = c(length(mech_names), length(mech_names), length(mats_val)),
               dimnames = list(mech_names, mech_names, names(mats_val)))
arr_d <- array(unlist(discovery_pat_mats), dim = c(length(mech_names), length(mech_names), length(discovery_pat_mats)),
               dimnames = list(mech_names, mech_names, names(discovery_pat_mats)))
cons_d <- apply(arr_d, c(1, 2), median)
ud <- cons_d[upper.tri(cons_d)]
set_seed("validation_B_null")
null_sim <- numeric(B)
for (b in seq_len(B)) {
  perm <- sample(mech_names)
  cons_p <- apply(arr_v[perm, perm, , drop = FALSE], c(1, 2), median)
  null_sim[b] <- cor(cons_p[upper.tri(cons_p)], ud, method = "spearman")
}
b2_tab <- data.table(similarity_observed = sim$similarity, null_q95 = q_null(null_sim, 0.95),
                     null_q99 = q_null(null_sim, 0.99), empirical_P = p_emp(sim$similarity, null_sim))
fwrite(b2_tab, file.path(outdir, "B2_coupling_similarity_null.tsv"), sep = "\t")
saveRDS(list(similarity = sim$similarity, consensus_val = sim$consensus_val), file.path(outdir, "B2_coupling_similarity.rds"))
log_msg("B2 coupling similarity:", round(sim$similarity, 3), "null q95:", round(q_null(null_sim, 0.95), 3))

# B4 patient-level consistency gate: sign consistency of coupling across OCT patients
sign_rows <- list()
pairs <- combn(mech_names, 2)
for (k in seq_len(ncol(pairs))) {
  i <- pairs[1, k]; j <- pairs[2, k]
  vals <- sapply(mats_val, function(M) M[i, j])
  cons_sgn <- sign(sim$consensus_val[i, j])
  sign_rows[[k]] <- data.table(mechanism_i = i, mechanism_j = j,
                               consensus = sim$consensus_val[i, j],
                               sign_consistency = if (cons_sgn == 0) NA_real_ else mean(sign(vals) == cons_sgn))
}
b4_tab <- rbindlist(sign_rows)
fwrite(b4_tab, file.path(outdir, "B4_coupling_sign_consistency.tsv"), sep = "\t")
b4_gate <- data.table(mean_sign_consistency = mean(b4_tab$sign_consistency, na.rm = TRUE),
                      frac_pairs_consistency_ge_0.6 = mean(b4_tab$sign_consistency >= 0.6, na.rm = TRUE))
fwrite(b4_gate, file.path(outdir, "B4_patient_consistency_gate.tsv"), sep = "\t")

# ---- B5 d=7/8/9 sensitivity of coupling consensus ----
d_sens_rows <- list()
for (dn in c("7", "8", "9")) {
  mats_d <- list()
  for (p in names(mats_val)) {
    idx <- which(vapply(pre, function(s) s$patient_id == p, logical(1)))
    Z <- do.call(rbind, lapply(idx, function(i) pre[[i]]$scores[[dn]]))
    mats_d[[p]] <- cor(Z, method = "spearman")
  }
  arr_dd <- array(unlist(mats_d), dim = c(length(mech_names), length(mech_names), length(mats_d)),
                  dimnames = list(mech_names, mech_names, names(mats_d)))
  cons_dd <- apply(arr_dd, c(1, 2), median)
  rho <- cor(sim$consensus_val[upper.tri(sim$consensus_val)], cons_dd[upper.tri(cons_dd)], method = "spearman")
  d_sens_rows[[dn]] <- data.table(d = as.integer(dn), consensus_similarity_to_d8 = rho,
                                  n_sign_flips = sum(sign(sim$consensus_val[upper.tri(sim$consensus_val)]) != sign(cons_dd[upper.tri(cons_dd)])))
}
b5_tab <- rbindlist(d_sens_rows)
fwrite(b5_tab, file.path(outdir, "B5_coupling_d_sensitivity.tsv"), sep = "\t")
log_msg("B5 d-sensitivity:", paste(b5_tab$d, round(b5_tab$consensus_similarity_to_d8, 3), sep = "=", collapse = "; "))

# ---- B3 trajectory/order replication ----
peak_tab_disc <- fread(file.path(ROOT, "08_discovery_trajectory", "mechanism_peak_positions.tsv"))
peaks_disc <- setNames(peak_tab_disc$peak_pseudotime, peak_tab_disc$mechanism)
traj_val <- validation_trajectory(pre)
if (is.null(traj_val)) {
  b3_tab <- data.table(status = "NOT_INTERPRETABLE")
} else {
  saveRDS(traj_val, file.path(outdir, "B3_trajectory.rds"))
  ord_cons <- peak_order_consistency(peaks_disc, traj_val$peaks, mech_names)
  set_seed("validation_B_null")
  tb <- cut(traj_val$pseudotime, breaks = 100, labels = FALSE)
  sec_idx <- split(seq_len(length(traj_val$pseudotime)), traj_val$spot_meta$section)
  Zv <- do.call(rbind, lapply(pre, function(s) s$scores[["8"]]))
  null_ord <- numeric(B)
  for (b in seq_len(B)) {
    Zp <- Zv
    for (sec in names(sec_idx)) Zp[sec_idx[[sec]], ] <- Zv[sample(sec_idx[[sec]]), ]
    peak_p <- numeric(length(mech_names)); names(peak_p) <- mech_names
    for (j in seq_along(mech_names)) {
      d <- data.table(tb = tb, s = Zp[, j])
      dd <- d[!is.na(tb), .(E = mean(s, na.rm = TRUE)), by = tb]
      peak_p[j] <- mean(traj_val$pseudotime[tb == dd$tb[which.max(dd$E)]], na.rm = TRUE)
    }
    null_ord[b] <- peak_order_consistency(peaks_disc, peak_p, mech_names)
  }
  b3_tab <- data.table(order_consistency_with_discovery = ord_cons,
                       null_q95 = q_null(null_ord, 0.95), null_q99 = q_null(null_ord, 0.99),
                       empirical_P = p_emp(ord_cons, null_ord),
                       trajectory_peaks = paste(paste(names(traj_val$peaks), round(traj_val$peaks, 2), sep = ":"), collapse = ";"))
}
fwrite(b3_tab, file.path(outdir, "B3_trajectory_order.tsv"), sep = "\t")
log_msg("B3 trajectory order consistency:", b3_tab$order_consistency_with_discovery)

# ---- B6 descriptive ecological leverage (variance of each direction in residual subspace) ----
# mechanism score variance across all OCT spots (descriptive)
Zall <- do.call(rbind, lapply(pre, function(s) s$scores[["8"]]))
b6_tab <- data.table(mechanism = mech_names, spot_variance = apply(Zall, 2, var))
fwrite(b6_tab, file.path(outdir, "B6_ecological_leverage.tsv"), sep = "\t")

# ---- decision ----
n_reproduce <- sum(b1_sum$frac_positive >= 0.7 & b1_sum$median_patient_Moran > 0)
coupling_pass <- b2_tab$similarity_observed > b2_tab$null_q95
traj_pass <- b3_tab$empirical_P <= 0.05
pat_gate <- b4_gate$mean_sign_consistency >= 0.6
decision <- data.table(
  n_mechanisms_reproduced = n_reproduce,
  coupling_similarity_pass = coupling_pass,
  trajectory_order_pass = traj_pass,
  patient_consistency_gate_pass = pat_gate,
  decision = ifelse(n_reproduce >= cfg$validation_min_mechanisms && coupling_pass && traj_pass && pat_gate,
                    "VALIDATION_B_OCT_SUCCESS", "VALIDATION_B_OCT_NOT_FULL")
)
fwrite(decision, file.path(outdir, "OCT_VALIDATION_DECISION.tsv"), sep = "\t")
writeLines(paste0("OCT_PRIMARY_COMPLETE ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(outdir, "OCT_PRIMARY_COMPLETE.flag"))
log_msg("COMPLETE 14: OCT; n_reproduced=", n_reproduce, " coupling=", coupling_pass,
        " traj=", traj_pass, " patgate=", pat_gate)