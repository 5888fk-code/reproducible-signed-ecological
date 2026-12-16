# 06_discovery_spatial_reproducibility.R - Phase II: section/patient spatial metrics + nulls + bootstrap
source("R/00_shared.R")
log_msg("START 06 discovery spatial reproducibility")

score_store <- readRDS(file.path(ROOT, "06_discovery_spatial_reproducibility", "discovery_mechanism_scores.rds"))
mech_names <- colnames(score_store[[1]]$scores[["8"]])
B <- cfg$B_spatial_null
workers <- max(1L, min(4L, parallel::detectCores(logical = TRUE)))

# ---- precompute per-section kNN graphs (primary k=6 + sensitivity 4,8,10) ----
graphs <- lapply(score_store, function(s) {
  xy <- as.matrix(s$coords[, .(pxl_row, pxl_col)])
  list(
    A6 = build_knn_graph(xy, cfg$k_primary),
    A4 = build_knn_graph(xy, 4L),
    A8 = build_knn_graph(xy, 8L),
    A10 = build_knn_graph(xy, 10L)
  )
})
names(graphs) <- vapply(score_store, function(s) paste0(s$patient, "__", s$section), character(1))

# ---- section-level metrics (d=8 primary) ----
sec_rows <- list()
for (si in seq_along(score_store)) {
  s <- score_store[[si]]
  S <- s$scores[["8"]]
  A <- graphs[[si]]$A6
  A4 <- graphs[[si]]$A4; A8 <- graphs[[si]]$A8; A10 <- graphs[[si]]$A10
  for (j in mech_names) {
    z <- S[, j]
    sd_z <- sd(z)
    hi <- z > quantile(z, 0.9, names = FALSE)
    lo <- z < median(z)
    zc <- z - mean(z)
    Az <- as.vector(A %*% zc)
    local_coherence <- mean(zc * Az, na.rm = TRUE) / var(z)
    # kNN same-high enrichment (mean neighbor high fraction among high spots / global)
    if (sum(hi) > 0) {
      nh_hi <- as.vector(A %*% hi)
      enrich <- mean(nh_hi[hi]) / max(mean(hi), 1e-9)
    } else enrich <- NA_real_
    # gradient magnitude over kNN edges
    grad <- if (sd_z > 0) mean(abs(as.vector(A %*% z) - z)) / sd_z else NA_real_
    # boundary fraction among high spots
    bdry <- if (sum(hi) > 0) mean(as.vector(A %*% lo)[hi] > 0) else NA_real_
    moran_k <- sapply(list(k4 = A4, k6 = A, k8 = A8, k10 = A10), function(Ak) {
      if (is.null(Ak)) NA_real_ else morans_I(z, Ak)
    })
    sec_rows[[length(sec_rows) + 1]] <- data.table(
      cohort = s$cohort, patient = s$patient, section = s$section, mechanism = j,
      Moran_k6 = moran_k["k6"], Moran_k4 = moran_k["k4"], Moran_k8 = moran_k["k8"], Moran_k10 = moran_k["k10"],
      GearyC_k6 = geary_C(z, A),
      spatial_variance = var(z),
      hotspot_fraction = mean(hi),
      local_spatial_coherence = local_coherence,
      knn_same_high_enrichment = enrich,
      gradient_magnitude = grad,
      boundary_fraction = bdry,
      n_spots = length(z)
    )
  }
}
sec_tab <- rbindlist(sec_rows)
fwrite(sec_tab, file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_spatial_metrics_section.tsv"), sep = "\t")

# ---- patient-level aggregation (section mean within patient) ----
pat_tab <- sec_tab[, .(
  patient_Moran_k6 = mean(Moran_k6, na.rm = TRUE),
  patient_Moran_k4 = mean(Moran_k4, na.rm = TRUE),
  patient_Moran_k8 = mean(Moran_k8, na.rm = TRUE),
  patient_Moran_k10 = mean(Moran_k10, na.rm = TRUE),
  patient_GearyC = mean(GearyC_k6, na.rm = TRUE),
  patient_spatial_variance = mean(spatial_variance, na.rm = TRUE),
  patient_hotspot_fraction = mean(hotspot_fraction, na.rm = TRUE),
  patient_local_coherence = mean(local_spatial_coherence, na.rm = TRUE),
  patient_knn_same_high_enrichment = mean(knn_same_high_enrichment, na.rm = TRUE),
  patient_gradient_magnitude = mean(gradient_magnitude, na.rm = TRUE),
  patient_boundary_fraction = mean(boundary_fraction, na.rm = TRUE),
  n_sections = .N
), by = .(patient, mechanism)]
fwrite(pat_tab, file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_spatial_metrics_patient.tsv"), sep = "\t")

# ---- reproducibility criteria (d=8, k=6) ----
crit_rows <- list()
for (j in mech_names) {
  pj <- pat_tab[mechanism == j]
  med <- median(pj$patient_Moran_k6, na.rm = TRUE)
  frac_pos <- mean(pj$patient_Moran_k6 > 0, na.rm = TRUE)
  crit_rows[[length(crit_rows) + 1]] <- data.table(
    mechanism = j, n_patients = nrow(pj),
    median_patient_Moran = med,
    frac_patients_Moran_positive = frac_pos,
    passes_median_gt0 = med > 0,
    passes_70pct = frac_pos >= cfg$patient_Moran_positive_frac_min
  )
}
crit_tab <- rbindlist(crit_rows)
fwrite(crit_tab, file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_patient_reproducibility_criteria.tsv"), sep = "\t")

# ---- patient bootstrap (resample patients with replacement) ----
set_seed("patient_bootstrap")
pat_boot <- list()
for (j in mech_names) {
  pj <- pat_tab[mechanism == j]$patient_Moran_k6
  bm <- numeric(B)
  for (b in seq_len(B)) bm[b] <- median(sample(pj, length(pj), replace = TRUE), na.rm = TRUE)
  pat_boot[[j]] <- data.table(mechanism = j, replicate = seq_len(B), bootstrap_median_patient_Moran = bm)
}
boot_tab <- rbindlist(pat_boot)
fwrite(boot_tab, file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_patient_bootstrap.tsv"), sep = "\t")
boot_sum <- boot_tab[, .(
  boot_q025 = quantile(bootstrap_median_patient_Moran, 0.025, na.rm = TRUE, names = FALSE),
  boot_q975 = quantile(bootstrap_median_patient_Moran, 0.975, na.rm = TRUE, names = FALSE),
  boot_P_median_gt0 = mean(bootstrap_median_patient_Moran > 0)
), by = mechanism]
fwrite(boot_sum, file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_patient_bootstrap_summary.tsv"), sep = "\t")

# ---- hierarchical spatial null (section -> patient -> cohort median) ----
set_seed("spatial_null")
# Precompute per-section score vectors to permute
scores_by_sec <- lapply(score_store, function(s) s$scores[["8"]])
sec_meta <- data.table(
  sec_key = vapply(score_store, function(s) paste0(s$patient, "__", s$section), character(1)),
  patient = vapply(score_store, function(s) s$patient, character(1))
)
null_run <- function(j) {
  null_med <- numeric(B)
  for (b in seq_len(B)) {
    pb <- numeric(nrow(sec_meta))
    for (si in seq_along(score_store)) {
      z <- scores_by_sec[[si]][, j]
      A <- graphs[[si]]$A6
      pb[si] <- if (is.null(A)) NA_real_ else morans_I(sample(z), A)
    }
    sdat <- data.table(sec_key = sec_meta$sec_key, patient = sec_meta$patient, m = pb)
    pdat <- sdat[, .(pm = mean(m, na.rm = TRUE)), by = patient]
    null_med[b] <- median(pdat$pm, na.rm = TRUE)
  }
  null_med
}
cl <- makeCluster(workers)
on.exit(stopCluster(cl), add = TRUE)
clusterExport(cl, c("score_store", "scores_by_sec", "graphs", "sec_meta", "morans_I", "B", "mech_names"), envir = environment())
clusterEvalQ(cl, { suppressPackageStartupMessages(library(Matrix)); library(data.table); NULL })
null_res <- parLapply(cl, mech_names, null_run)
null_tab <- rbindlist(lapply(seq_along(mech_names), function(k) data.table(
  mechanism = mech_names[k], replicate = seq_len(B), null_median_patient_Moran = null_res[[k]]
)))
fwrite(null_tab, file.path(ROOT, "13_nulls", "spatial_reproducibility_null.tsv"), sep = "\t")

null_sum <- rbindlist(lapply(seq_along(mech_names), function(k) {
  obs <- crit_tab[mechanism == mech_names[k]]$median_patient_Moran
  nv <- null_res[[k]]
  data.table(mechanism = mech_names[k],
             observed = obs,
             null_q95 = q_null(nv, 0.95), null_q99 = q_null(nv, 0.99),
             empirical_P = p_emp(obs, nv))
}))
fwrite(null_sum, file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_patient_spatial_null_summary.tsv"), sep = "\t")
log_msg("COMPLETE 06: section/patient metrics, bootstrap, hierarchical null (B=", B, ")")