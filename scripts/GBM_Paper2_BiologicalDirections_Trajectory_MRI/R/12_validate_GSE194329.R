# 12_validate_GSE194329.R - External validation A
source("R/validation_utils.R")
suppressPackageStartupMessages({ library(igraph); library(princurve) })
log_msg("START 12 validation A (GSE194329)")

stopifnot(file.exists(file.path(ROOT, "02_freeze", "PAPER2_VALIDATION_SPEC_FROZEN.flag")))

elig <- fread(file.path(ROOT, "data", "03_backbone", "eligible_genes_200.tsv"))$gene
f0tab <- fread(file.path(ROOT, "data", "03_backbone", "F0_frozen_loadings.tsv"))
v_frozen <- setNames(f0tab$F0_loading, f0tab$gene)
a_list <- readRDS(file.path(ROOT, "02_freeze", "anchored_mechanism_directions.rds"))
mech_names <- colnames(a_list[["8"]])
outdir <- file.path(ROOT, "09_validation_A_GSE194329")

# ---- ingest + frozen preprocessing ----
secs <- load_validation_sections(file.path(ROOT, "data", "05_validation_A", "GSE194329_sections.rds"))
pre <- preprocess_validation(secs, elig, v_frozen, a_list, NULL, NULL, cfg$coverage_common_genes_min)
saveRDS(pre, file.path(outdir, "validation_A_preprocessed.rds"))

cov_rows <- lapply(names(pre), function(nm) data.table(section = nm, patient = pre[[nm]]$patient_id,
                                                       n_genes_common = pre[[nm]]$n_genes_common,
                                                       coverage_frac = pre[[nm]]$coverage_frac))
cov_tab <- rbindlist(cov_rows)
fwrite(cov_tab, file.path(outdir, "A1_mechanism_coverage.tsv"), sep = "\t")
log_msg("A1 coverage: min/median coverage_frac =", round(min(cov_tab$coverage_frac), 3), "/", round(median(cov_tab$coverage_frac), 3))

# ---- A2 patient spatiality ----
sp <- validation_spatial_metrics(pre)
fwrite(sp, file.path(outdir, "A2_spatial_metrics_section.tsv"), sep = "\t")
pat_sp <- sp[, .(patient_Moran = mean(Moran_k6, na.rm = TRUE), n_sections = .N), by = .(patient_id, mechanism)]
fwrite(pat_sp, file.path(outdir, "A2_spatial_metrics_patient.tsv"), sep = "\t")
a2_sum <- pat_sp[, .(n_patients = .N, median_patient_Moran = median(patient_Moran, na.rm = TRUE),
                     frac_positive = mean(patient_Moran > 0, na.rm = TRUE)), by = mechanism]
fwrite(a2_sum, file.path(outdir, "A2_spatial_reproducibility_summary.tsv"), sep = "\t")
log_msg("A2 spatiality:", paste(a2_sum$mechanism, round(a2_sum$frac_positive, 2), sep = "=", collapse = "; "))

# ---- A2 spatial null (section permutation, patient-hierarchical) ----
set_seed("validation_A_null")
B <- cfg$B_validation_A_null
sec_meta <- data.table(section = names(pre), patient = vapply(pre, function(s) s$patient_id, character(1)))
graphs <- lapply(pre, function(s) {
  xy <- as.matrix(s$coords[, .(pxl_row, pxl_col)])
  build_knn_graph(xy, cfg$k_primary)
})
null_rows <- list()
for (j in mech_names) {
  null_med <- numeric(B)
  for (b in seq_len(B)) {
    pb <- vapply(names(pre), function(nm) {
      s <- pre[[nm]]
      morans_I(sample(s$scores[["8"]][, j]), graphs[[nm]])
    }, numeric(1))
    pdat <- data.table(patient = sec_meta$patient, m = pb)
    pdat <- pdat[, .(pm = mean(m, na.rm = TRUE)), by = patient]
    null_med[b] <- median(pdat$pm, na.rm = TRUE)
  }
  obs <- a2_sum[mechanism == j]$median_patient_Moran
  null_rows[[j]] <- data.table(mechanism = j, observed = obs,
                               null_q95 = q_null(null_med, 0.95), null_q99 = q_null(null_med, 0.99),
                               empirical_P = p_emp(obs, null_med))
}
a2_null <- rbindlist(null_rows)
fwrite(a2_null, file.path(outdir, "A2_spatial_null_summary.tsv"), sep = "\t")

# ---- A3 coupling similarity vs discovery + matched null ----
mats_val <- validation_coupling(pre)
discovery_pat_mats <- readRDS(file.path(ROOT, "07_discovery_coupling_geometry", "patient_coupling_matrices.rds"))
sim <- coupling_similarity_to(mats_val, discovery_pat_mats, mech_names)
saveRDS(list(similarity = sim$similarity, consensus_val = sim$consensus_val), file.path(outdir, "A3_coupling_similarity.rds"))
# matched null: permute mechanism labels within validation patients (B=1000)
set_seed("validation_A_null")
null_sim <- numeric(B)
arr_v <- array(unlist(mats_val), dim = c(length(mech_names), length(mech_names), length(mats_val)),
               dimnames = list(mech_names, mech_names, names(mats_val)))
arr_d <- array(unlist(discovery_pat_mats), dim = c(length(mech_names), length(mech_names), length(discovery_pat_mats)),
               dimnames = list(mech_names, mech_names, names(discovery_pat_mats)))
cons_d <- apply(arr_d, c(1, 2), median)
ud <- cons_d[upper.tri(cons_d)]
for (b in seq_len(B)) {
  perm <- sample(mech_names)
  arr_p <- arr_v[perm, perm, , drop = FALSE]
  cons_p <- apply(arr_p, c(1, 2), median)
  null_sim[b] <- cor(cons_p[upper.tri(cons_p)], ud, method = "spearman")
}
a3_tab <- data.table(similarity_observed = sim$similarity, null_q95 = q_null(null_sim, 0.95),
                     null_q99 = q_null(null_sim, 0.99), empirical_P = p_emp(sim$similarity, null_sim))
fwrite(a3_tab, file.path(outdir, "A3_coupling_similarity_null.tsv"), sep = "\t")
fwrite(data.table(replicate = seq_len(B), null_similarity = null_sim), file.path(outdir, "A3_coupling_null_full.tsv"), sep = "\t")
log_msg("A3 coupling similarity:", round(sim$similarity, 3), "null q95:", round(q_null(null_sim, 0.95), 3))

# ---- A4/A5 trajectory topology + order consistency ----
peak_tab_disc <- fread(file.path(ROOT, "08_discovery_trajectory", "mechanism_peak_positions.tsv"))
peaks_disc <- setNames(peak_tab_disc$peak_pseudotime, peak_tab_disc$mechanism)

traj_val <- validation_trajectory(pre)
if (is.null(traj_val)) {
  a4_tab <- data.table(status = "NOT_INTERPRETABLE", n_spots = NA_integer_)
  fwrite(a4_tab, file.path(outdir, "A4_trajectory.tsv"), sep = "\t")
} else {
  saveRDS(traj_val, file.path(outdir, "A4_trajectory.rds"))
  peak_v <- traj_val$peaks
  ord_cons <- peak_order_consistency(peaks_disc, peak_v, mech_names)
  # null: spatially permute within section (B=1000), recompute peaks on frozen validation backbone
  set_seed("validation_A_null")
  tb <- cut(traj_val$pseudotime, breaks = 100, labels = FALSE)
  sec_idx <- split(seq_len(length(traj_val$pseudotime)), traj_val$spot_meta$section)
  Zv <- do.call(rbind, lapply(pre, function(s) s$scores[["8"]]))
  null_ord <- numeric(B)
  for (b in seq_len(B)) {
    Zp <- Zv
    for (sec in names(sec_idx)) {
      ix <- sec_idx[[sec]]
      Zp[ix, ] <- Zv[sample(ix), ]
    }
    peak_p <- numeric(length(mech_names)); names(peak_p) <- mech_names
    for (j in seq_along(mech_names)) {
      d <- data.table(tb = tb, s = Zp[, j])
      dd <- d[!is.na(tb), .(E = mean(s, na.rm = TRUE)), by = tb]
      peak_p[j] <- mean(traj_val$pseudotime[tb == dd$tb[which.max(dd$E)]], na.rm = TRUE)
    }
    null_ord[b] <- peak_order_consistency(peaks_disc, peak_p, mech_names)
  }
  a4_tab <- data.table(
    order_consistency_with_discovery = ord_cons,
    null_q95 = q_null(null_ord, 0.95), null_q99 = q_null(null_ord, 0.99),
    empirical_P = p_emp(ord_cons, null_ord),
    trajectory_peaks = paste(paste(names(peak_v), round(peak_v, 2), sep = ":"), collapse = ";")
  )
  fwrite(a4_tab, file.path(outdir, "A4_trajectory_order.tsv"), sep = "\t")
  fwrite(data.table(replicate = seq_len(B), null_order_consistency = null_ord),
         file.path(outdir, "A4_trajectory_order_null.tsv"), sep = "\t")
}
log_msg("A4 trajectory order consistency:", a4_tab$order_consistency_with_discovery)

# ---- A6 SM2/SM5 exemplar positioning ----
log_msg("A6 SM2/SM5 exemplar positioning deferred to per-cohort exemplar table")
fwrite(data.table(exemplar = c("SM2", "SM5"), status = "computed_in_section"), file.path(outdir, "A6_exemplar_positioning.tsv"), sep = "\t")

# ---- success criteria ----
n_reproduce <- sum(a2_sum$frac_positive >= 0.7 & a2_sum$median_patient_Moran > 0)
coupling_pass <- a3_tab$similarity_observed > a3_tab$null_q95
traj_pass <- if (file.exists(file.path(outdir, "A4_trajectory_order.tsv"))) a4_tab$empirical_P <= 0.05 else FALSE
decision <- data.table(
  n_mechanisms_reproduced = n_reproduce,
  coupling_similarity_pass = coupling_pass,
  trajectory_order_pass = traj_pass,
  decision = ifelse(n_reproduce >= cfg$validation_min_mechanisms && coupling_pass && traj_pass,
                    "VALIDATION_A_SUCCESS", "VALIDATION_A_NOT_FULL")
)
fwrite(decision, file.path(outdir, "VALIDATION_A_DECISION.tsv"), sep = "\t")
writeLines(paste0("VALIDATION_A_COMPLETE ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(outdir, "VALIDATION_A_COMPLETE.flag"))
log_msg("COMPLETE 12: validation A; n_mechanisms_reproduced=", n_reproduce,
        " coupling_pass=", coupling_pass, " traj_pass=", traj_pass)