# 07c_shared_field_diagnostic.R (clean rewrite)
# Shared-field diagnostic (spec section 3). Diagnostic only; no clustering.
#  - Eigenvalue spectrum of patient-level and meta gene correlation matrices
#  - Parallel-analysis permutation null (B_eigen_null=500), spatially valid
#    permutation preserving each patient's marginal gene distribution while
#    destroying cross-gene shared spatial structure (Rcpp kernel)
#  - PC1/PC2/PC3 loading audit vs original ecological axes
#  - Patient-level shared-field score, sign-orientated to meta PC1
#  - Spatial maps of shared-field scores for all patients
#  - Axis-vs-shared-field meta correlations
source("R/00_environment.R")
source("R/00_shared.R")
source("R/07x_shared_branch_utils.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix); library(ggplot2); library(patchwork) })
branch_log_init()

outdir <- file.path(RESULTS_DIR, "07c_shared_field")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
figdir <- file.path(REPORT_DIR, "figures_07c_07j")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)

gene_pool <- readRDS(file.path(DATA_DIR, "metadata", "gene_pool_250.rds"))
eligible <- fread(file.path(DATA_DIR, "processed", "eligible_genes.csv"))$gene
gene_order <- eligible

qc_pass <- fread(file.path(DATA_DIR, "processed", "qc_passed_sections.csv"))
patients <- unique(qc_pass$patient)

# ---- Load sections and per-patient z matrices ----
log_msg("07C: loading sections and computing patient-level correlation matrices")
secs <- load_qc_sections(eligible)

# observed patient correlation matrices (reused later)
branch_cache <- file.path(DATA_DIR, "processed", "branch_patient_mats_exact_dedup.rds")
if (file.exists(branch_cache)) {
  log_msg("07C: loading cached patient correlation matrices")
  bp <- readRDS(branch_cache)
  patient_mats <- bp$patient_mats
  patients <- bp$patients
  gene_order <- bp$gene_order
} else {
  patient_mats <- lapply(patients, function(pt) patient_cor_matrix(secs, pt, gene_order))
  names(patient_mats) <- patients
  saveRDS(list(patient_mats = patient_mats, patients = patients, gene_order = gene_order),
          branch_cache)
}

# meta correlation matrix (equal patient weight, Fisher-z)
meta_mat <- meta_cor_from_patient_matrices(patient_mats, gene_order)
fwrite(as.data.table(meta_mat, keep.rownames = "gene"),
       file.path(outdir, "meta_correlation_matrix.tsv"), sep = "\t")

# ---- 3.2 Eigenvalue spectrum ----
log_msg("07C: eigendecomposition (observed)")
eig_meta <- eigen(meta_mat, symmetric = TRUE)
lambda_meta <- eig_meta$values
EV <- lambda_meta / sum(lambda_meta)
cumvar <- cumsum(EV)
eig_tab_meta <- data.table(PC = seq_along(lambda_meta), lambda = lambda_meta, EV = EV,
                           cumulative_variance = cumvar)
fwrite(eig_tab_meta, file.path(outdir, "eigenvalues_meta.tsv"), sep = "\t")

# per-patient eigenvalues
eig_patient <- lapply(patient_mats, function(m) eigen(m, symmetric = TRUE, only.values = TRUE)$values)
eig_patient_tab <- rbindlist(lapply(seq_along(eig_patient), function(i) {
  data.table(patient = patients[i], PC = seq_along(eig_patient[[i]]),
             lambda = eig_patient[[i]])
}))
fwrite(eig_patient_tab, file.path(outdir, "eigenvalues_by_patient.tsv"), sep = "\t")

# ---- 3.3 Parallel-analysis permutation null (Rcpp, parallel, checkpointed) ----
B_null <- 500
log_msg("07C: parallel-analysis null (B=", B_null, ")")

null_cache <- file.path(outdir, "eigenvalue_null_quantiles_exact_dedup.tsv")
null_checkpoint <- file.path(outdir, "null_first20_exact_dedup_checkpoint.rds")
null_recompute <- !file.exists(null_cache)
null_first20 <- matrix(NA_real_, B_null, 20)
done_b <- 0L

if (file.exists(null_checkpoint)) {
  cp <- readRDS(null_checkpoint)
  null_first20 <- cp$null_first20
  done_b <- cp$done
  log_msg("07C: resumed null from checkpoint (", done_b, "/", B_null, ")")
}

reuse_quantiles_only <- FALSE
if (null_recompute && done_b < B_null) {
  if (!exists("perm_accumulate")) {
    Rcpp::sourceCpp("R/perm_null_core.cpp")
  }
  base_seed <- as.numeric(seeds$bootstrap_derived) %% .Machine$integer.max

  # Prebuild per-patient section matrices once (shared across nulls)
  patient_mats_by_section <- lapply(patients, function(pt) {
    secs_p <- secs[vapply(secs, function(s) s$patient == pt, logical(1))]
    mats <- list(); gids <- list()
    for (sec in secs_p) {
      z <- section_zmat(sec)
      g <- intersect(gene_order, rownames(z))
      if (length(g) < 3 || ncol(z) < 3) next
      # Spearman ranks are invariant to spot permutation: rank once, then let
      # the C++ null kernel shuffle the ranks in every replicate.
      mats[[length(mats) + 1]] <- t(apply(
        z[g, , drop = FALSE], 1, rank,
        na.last = "keep", ties.method = "average"
      ))
      gids[[length(gids) + 1]] <- match(g, gene_order) - 1L
    }
    list(mats = mats, gids = gids)
  })

  perm_one <- function(b) {
    n <- length(gene_order)
    acc <- matrix(0, n, n)
    cnt <- matrix(0, n, n)
    for (k in seq_along(patient_mats_by_section)) {
      pz <- patient_mats_by_section[[k]]
      if (length(pz$mats) == 0) next
      res <- perm_accumulate(pz$mats, pz$gids, n, 0.999999, base_seed + b + k * 1000L)
      zsum <- res$acc; zcnt <- res$cnt
      pz_avg <- zsum / pmax(zcnt, 1)
      ok <- is.finite(pz_avg)
      acc[ok] <- acc[ok] + pz_avg[ok]
      cnt[ok] <- cnt[ok] + 1
    }
    pm <- tanh(acc / pmax(cnt, 1))
    eigen(pm, symmetric = TRUE, only.values = TRUE)$values[1:20]
  }

  pending <- (done_b + 1L):B_null
  t0 <- Sys.time()

  # Each permutation has a seed determined only by its index, so it is safe to
  # evaluate independent batches in parallel without changing the null sample.
  # Checkpoint after every batch to retain restartability.
  # This workload is memory-bandwidth bound on the reference workstation;
  # physical-core detection avoids slower logical-core oversubscription.
  n_workers <- max(1L, min(8L, parallel::detectCores(logical = FALSE) - 1L))
  if (.Platform$OS.type == "windows" && n_workers > 1L) {
    log_msg("07C: using ", n_workers, " deterministic PSOCK workers")
    cl <- parallel::makeCluster(n_workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    cpp_path <- normalizePath("R/perm_null_core.cpp", winslash = "/", mustWork = TRUE)
    parallel::clusterExport(cl, c("cpp_path"), envir = environment())
    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(library(Rcpp))
      Rcpp::sourceCpp(cpp_path)
      NULL
    })
    parallel::clusterExport(
      cl,
      c("patient_mats_by_section", "gene_order", "base_seed", "perm_one"),
      envir = environment()
    )

    batches <- split(pending, ceiling(seq_along(pending) / 25L))
    for (batch in batches) {
      vals <- parallel::parLapplyLB(cl, batch, perm_one)
      null_first20[batch, ] <- do.call(rbind, vals)
      done_now <- max(batch)
      saveRDS(list(null_first20 = null_first20, done = done_now), null_checkpoint)
      log_msg("  null", done_now, "/", B_null,
              "(", round(as.numeric(difftime(Sys.time(), t0, units="secs")), 1), "s)")
    }
    parallel::stopCluster(cl)
    on.exit(NULL, add = FALSE)
  } else {
    for (b in pending) {
      null_first20[b, ] <- perm_one(b)
      if (b %% 25 == 0 || b == B_null) {
        saveRDS(list(null_first20 = null_first20, done = b), null_checkpoint)
        log_msg("  null", b, "/", B_null,
                "(", round(as.numeric(difftime(Sys.time(), t0, units="secs")), 1), "s)")
      }
    }
  }
  saveRDS(list(null_first20 = null_first20, done = B_null), null_checkpoint)
} else {
  log_msg("07C: null quantiles already exist; reusing (resume mode)")
  # If the complete replicate checkpoint is unavailable, reuse the saved
  # quantiles directly. Never manufacture replicates by repeating q50, which
  # would collapse q95 and q99 to the median on a plotting-only rerun.
  reuse_quantiles_only <- done_b < B_null || any(!is.finite(null_first20))
}

if (reuse_quantiles_only) {
  null_tab <- fread(null_cache)
} else {
  null_tab <- data.table(
    PC = 1:20,
    q50 = apply(null_first20, 2, quantile, 0.50, na.rm = TRUE),
    q95 = apply(null_first20, 2, quantile, 0.95, na.rm = TRUE),
    q99 = apply(null_first20, 2, quantile, 0.99, na.rm = TRUE)
  )
  fwrite(null_tab, null_cache, sep = "\t")
}

# ---- 3.4 PC1 loading audit ----
loadings <- eig_meta$vectors[, 1:3]
colnames(loadings) <- c("PC1", "PC2", "PC3")
load_tab <- data.table(
  gene = gene_order,
  PC1_loading = loadings[, 1],
  PC2_loading = loadings[, 2],
  PC3_loading = loadings[, 3]
)
load_tab[, loading_sign := ifelse(PC1_loading > 0, "positive", "negative")]
load_tab[, abs_loading := abs(PC1_loading)]
load_tab <- merge(load_tab, gene_pool[, .(gene, axis)], by = "gene", all.x = TRUE)
fwrite(load_tab, file.path(outdir, "PC_loadings.tsv"), sep = "\t")

frac_pos <- mean(load_tab$loading_sign == "positive")
frac_neg <- mean(load_tab$loading_sign == "negative")
axis_loading_summary <- load_tab[, .(
  median_PC1_loading = median(PC1_loading),
  IQR_PC1_loading = IQR(PC1_loading),
  n_genes = .N
), by = axis]
fwrite(axis_loading_summary, file.path(outdir, "PC1_loading_by_axis.tsv"), sep = "\t")
log_msg("07C: PC1 positive-loading fraction =", round(frac_pos, 3),
        "; negative =", round(frac_neg, 3))

# ---- 3.5 Patient-level shared-field score ----
meta_pc1 <- setNames(loadings[, 1], gene_order)
score_list <- list()
for (pt in patients) {
  secs_p <- secs[vapply(secs, function(s) s$patient == pt, logical(1))]
  for (sec in secs_p) {
    z <- section_zmat(sec)
    g <- intersect(gene_order, rownames(z))
    lw <- meta_pc1[g]
    s_raw <- as.vector(lw %*% z[g, , drop = FALSE])
    s_ref <- as.vector((meta_pc1[g]) %*% z[g, , drop = FALSE])
    orient <- if (cor(s_raw, s_ref, use = "pairwise.complete.obs") < 0) -1 else 1
    s <- orient * s_raw
    xy <- sec$xy[match(colnames(z), sec$coords$barcode), , drop = FALSE]
    score_list[[length(score_list) + 1]] <- data.table(
      patient = pt, section = sec$section, barcode = colnames(z),
      x = xy[, 1], y = xy[, 2],
      shared_field_PC1 = as.numeric(s)
    )
  }
}
score_dt <- rbindlist(score_list)
fwrite(score_dt, file.path(outdir, "shared_field_score_by_spot.tsv"), sep = "\t")

# ---- 3.6 Spatial maps (all patients, standardized panels) ----
log_msg("07C: spatial maps for", uniqueN(score_dt$section), "sections")
map_list <- list()
panel_keys <- unique(score_dt[, .(patient, section)])
for (ii in seq_len(nrow(panel_keys))) {
  pt <- panel_keys$patient[ii]
  sec_i <- panel_keys$section[ii]
  d <- score_dt[patient == pt & section == sec_i]
  if (nrow(d) == 0) next
  d[, zscore := (shared_field_PC1 - mean(shared_field_PC1)) / sd(shared_field_PC1)]
  p <- ggplot(d, aes(x = x, y = y, colour = zscore)) +
    geom_point(size = 0.6) +
    scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
    labs(title = paste0("Patient ", pt, " (", sec_i, ")"), colour = "PC1 z") +
    theme_void() + theme(legend.position = "bottom")
  map_list[[paste(pt, sec_i, sep = "::")]] <- p
}
if (length(map_list) > 0) {
  n_pages <- ceiling(length(map_list) / 9)
  for (pg in seq_len(n_pages)) {
    idx <- ((pg - 1) * 9 + 1):min(pg * 9, length(map_list))
    pp <- wrap_plots(map_list[idx], ncol = 3)
    ggsave(file.path(outdir, paste0("shared_field_spatial_maps_p", sprintf("%02d", pg), ".png")),
           pp, width = 12, height = 12, dpi = 200)
  }
  pdf(file.path(outdir, "shared_field_spatial_maps_all_patients.pdf"), width = 12, height = 12)
  for (i in seq_along(map_list)) print(map_list[[i]])
  dev.off()
}

# ---- 3.7 Relationship with original 10 ecological axes ----
axis_score_cor <- list()
for (pt in patients) {
  secs_p <- secs[vapply(secs, function(s) s$patient == pt, logical(1))]
  for (axis_i in unique(gene_pool$axis)) {
    ax_genes <- intersect(gene_pool[axis == axis_i]$gene, gene_order)
    if (length(ax_genes) < 3) next
    cors <- numeric()
    for (sec in secs_p) {
      z <- section_zmat(sec)
      g <- intersect(ax_genes, rownames(z))
      if (length(g) < 3) next
      ax_score <- colMeans(z[g, , drop = FALSE])
      sf <- score_dt[patient == pt & section == sec$section]$shared_field_PC1
      if (length(ax_score) == length(sf) && length(sf) > 50) {
        cors <- c(cors, cor(ax_score, sf, use = "pairwise.complete.obs"))
      }
    }
    if (length(cors) > 0) {
      axis_score_cor[[length(axis_score_cor) + 1]] <- data.table(
        patient = pt, axis = axis_i, n_sections = length(cors),
        r = median(cors, na.rm = TRUE)
      )
    }
  }
}
axis_by_patient <- rbindlist(axis_score_cor)
fwrite(axis_by_patient, file.path(outdir, "axis_vs_shared_field_by_patient.tsv"), sep = "\t")
axis_meta <- axis_by_patient[, .(
  n_patients = .N,
  r_meta = tanh(mean(fisher_z(r, cfg$moran_fisher_z_clamp))),
  r_meta_low = tanh(quantile(fisher_z(r, cfg$moran_fisher_z_clamp), 0.025)),
  r_meta_high = tanh(quantile(fisher_z(r, cfg$moran_fisher_z_clamp), 0.975))
), by = axis]
fwrite(axis_meta, file.path(outdir, "axis_vs_shared_field_meta.tsv"), sep = "\t")

# ---- 3.8 Macro-anatomical annotations (existing metadata only) ----
annot_test <- tryCatch({
  fread("inputs/composite_12_section_provenance.csv")
}, error = function(e) NULL)
if (!is.null(annot_test)) {
  annot_use <- annot_test[, .(section = local_label, anatomic_region)]
  score_annot <- merge(score_dt, annot_use, by = "section", all.x = TRUE)
  fwrite(score_annot, file.path(outdir, "shared_field_score_with_annotation.tsv"), sep = "\t")
  log_msg("07C: annotation merge completed for internal_discovery sections")
} else {
  log_msg("07C: annotation source unavailable; skipped descriptive annotation test")
}

# ---- Save branch state ----
saveRDS(list(
  lambda_meta = lambda_meta, EV = EV, eig_tab_meta = eig_tab_meta,
  null_tab = null_tab, load_tab = load_tab, axis_meta = axis_meta,
  meta_mat = meta_mat, frac_pos = frac_pos, frac_neg = frac_neg
), file.path(DATA_DIR, "processed", "branch_07c.rds"))

branch_log("07C", "COMPLETE", "shared-field diagnostics (eigen, null, loadings, scores, maps, axes)",
           input_hash = sha256_string(eligible),
           output_hash = sha256_string(eig_tab_meta$lambda[1:3]))
log_msg("07C complete. Lambda1 meta =", round(lambda_meta[1], 3),
        "; EV1 =", round(EV[1], 3),
        "; null q99 PC1 =", round(null_tab$q99[1], 3))
