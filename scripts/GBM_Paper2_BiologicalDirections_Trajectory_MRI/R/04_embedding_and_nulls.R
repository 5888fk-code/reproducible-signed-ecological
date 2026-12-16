# 04_embedding_and_nulls.R - Phase I-B: mechanism embedding energy + matched nulls
source("R/00_shared.R")
log_msg("START 04 mechanism embedding + matched nulls")

freeze_dir <- file.path(ROOT, "data", "03_backbone")
m_vectors <- readRDS(file.path(ROOT, "02_freeze", "mechanism_direction_vectors.rds"))
gene_space <- rownames(m_vectors)
mech_names <- colnames(m_vectors)

# ---- frozen F0 direction (normalized) ----
f0tab <- fread(file.path(freeze_dir, "F0_frozen_loadings.tsv"))
v <- setNames(f0tab$F0_loading, f0tab$gene)
v <- v[gene_space]
f0 <- v / sqrt(sum(v^2))
P_F0 <- outer(f0, f0)

# ---- U for d = 7, 8, 9 ----
U8 <- readRDS(file.path(freeze_dir, "discovery_q99_subspace_U.rds"))   # 201 x 8
bb <- readRDS(file.path(ROOT, "03_paper1_backbone", "backbone_reproduction.rds"))
eig9 <- bb$eig9[gene_space]
U7 <- U8[, 1:7, drop = FALSE]
U9 <- cbind(U8, eig9)
U_list <- list("7" = U7, "8" = U8, "9" = U9)

# ---- gene-level matching statistics from discovery ----
# Use the 41 analysis-included discovery sections (exact dedup), frozen 201-gene space.
manifest <- fread(file.path(ROOT, "01_manifests", "discovery_patient_section_manifest.tsv"))
incl <- manifest[analysis_include == TRUE]
raw_dir <- file.path(ROOT, "data", "01_discovery_raw")

gene_stats <- data.table(gene = gene_space)
gene_stats[, detection_rate := 0]
gene_stats[, mean_z := 0]
gene_stats[, var_z := 0]
gene_stats[, moran_median := NA_real_]
gene_stats[, coverage := 0]

n_sec <- nrow(incl)
moran_acc <- matrix(0, length(gene_space), n_sec)
detect_acc <- matrix(0, length(gene_space), n_sec)
zmean_acc <- matrix(0, length(gene_space), n_sec)
zvar_acc <- matrix(0, length(gene_space), n_sec)
cov_cnt <- integer(n_sec)

for (i in seq_len(n_sec)) {
  key <- paste0(incl$cohort[i], "__", incl$section[i])
  f <- file.path(raw_dir, paste0("section_", key, ".rds"))
  s <- readRDS(f)
  mat <- s$mat[intersect(gene_space, rownames(s$mat)), , drop = FALSE]
  g <- rownames(mat)
  gi <- match(g, gene_space)
  coords_s <- as.data.table(s$coords)[barcode %in% colnames(mat)]
  stopifnot(nrow(coords_s) == ncol(mat))
  z <- section_z(mat)
  cnt <- as.matrix(mat)
  det <- rowMeans(cnt > 0)
  mz <- rowMeans(z)
  vz <- apply(z, 1, var)
  detect_acc[gi, i] <- det
  zmean_acc[gi, i] <- mz
  zvar_acc[gi, i] <- vz
  cov_cnt[i] <- length(g)
  xy <- as.matrix(coords_s[, .(pxl_row, pxl_col)])
  A <- build_knn_graph(xy, k = cfg$k_primary)
  if (!is.null(A)) {
    for (gidx in seq_along(g)) {
      zz <- z[gidx, ]
      moran_acc[gi[gidx], i] <- morans_I(zz, A)
    }
  }
}
gene_stats[, detection_rate := rowMeans(detect_acc, na.rm = TRUE)]
gene_stats[, mean_z := rowMeans(zmean_acc, na.rm = TRUE)]
gene_stats[, var_z := rowMeans(zvar_acc, na.rm = TRUE)]
gene_stats[, coverage := rowSums(!is.na(zmean_acc))]
gene_stats[, moran_median := apply(moran_acc, 1, function(x) median(x, na.rm = TRUE))]
gene_stats[, abs_F0_loading := abs(v[gene_space])]
gene_stats[, n_genes := length(gene_space)]

fwrite(gene_stats, file.path(ROOT, "05_discovery_embedding", "gene_matching_statistics.tsv"), sep = "\t")

# ---- embedding computation ----
obs_rows <- list()
for (dname in names(U_list)) {
  d <- as.integer(dname)
  U_d <- U_list[[dname]]
  P_SR <- U_d %*% t(U_d)
  for (j in mech_names) {
    m_j <- m_vectors[, j]
    m_tilde <- as.vector((diag(length(gene_space)) - P_F0) %*% m_j)
    a_raw <- as.vector(P_SR %*% m_tilde)
    E <- sum(a_raw^2) / sum(m_tilde^2)
    obs_rows[[length(obs_rows) + 1]] <- data.table(
      d = d, mechanism = j, n_genes = sum(m_j != 0),
      E_observed = E, m_tilde_norm2 = sum(m_tilde^2), a_raw_norm2 = sum(a_raw^2)
    )
  }
}
obs_tab <- rbindlist(obs_rows)
fwrite(obs_tab, file.path(ROOT, "05_discovery_embedding", "mechanism_embedding_observed.tsv"), sep = "\t")

# save anchored direction vectors a_j(d) for each d (used for scoring)
a_list <- list()
for (dname in names(U_list)) {
  d <- as.integer(dname)
  U_d <- U_list[[dname]]
  P_SR <- U_d %*% t(U_d)
  P_F0d <- diag(length(gene_space)) - P_F0
  a_mat <- matrix(0, length(gene_space), length(mech_names), dimnames = list(gene_space, mech_names))
  for (j in mech_names) {
    m_tilde <- as.vector(P_F0d %*% m_vectors[, j])
    a_raw <- as.vector(P_SR %*% m_tilde)
    nrm <- sqrt(sum(a_raw^2))
    a_mat[, j] <- if (nrm > 0) a_raw / nrm else a_raw
  }
  a_list[[dname]] <- a_mat
}
saveRDS(a_list, file.path(ROOT, "02_freeze", "anchored_mechanism_directions.rds"))
log_msg("anchored mechanism directions saved for d = 7, 8, 9")

# ---- matched nulls ----
set_seed("mechanism_embedding_null")
B <- cfg$B_embedding_null
std <- function(x) { s <- sd(x, na.rm = TRUE); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x, na.rm = TRUE)) / s }
feat <- gene_stats[, .(gene, detection_rate, mean_z, var_z, moran_median, abs_F0_loading, coverage)]
feat[, (paste0("z_", c("detection_rate", "mean_z", "var_z", "moran_median", "abs_F0_loading", "coverage"))) :=
       list(std(detection_rate), std(mean_z), std(var_z), std(moran_median), std(abs_F0_loading), std(coverage))]
feat_mat <- as.matrix(feat[, .(z_detection_rate, z_mean_z, z_var_z, z_moran_median, z_abs_F0_loading, z_coverage)])
rownames(feat_mat) <- feat$gene

null_full <- list()
null_summary <- list()
for (j in mech_names) {
  mj <- m_vectors[, j]
  set_size <- sum(mj != 0)
  mech_genes <- names(mj[mj != 0])
  # mechanism centroid in standardized matching space
  cent <- colMeans(feat_mat[mech_genes, , drop = FALSE])
  cand <- setdiff(gene_space, mech_genes)
  dist_c <- apply(feat_mat[cand, , drop = FALSE], 1, function(x) sqrt(sum((x - cent)^2)))
  w <- exp(-0.5 * dist_c^2)
  w <- w / sum(w)
  nullE <- numeric(B)
  for (b in seq_len(B)) {
    null_genes <- sample(cand, size = min(set_size, length(cand)), replace = FALSE, prob = w)
    m_null <- m_vectors[, j]
    m_null[] <- 0
    m_null[null_genes] <- 1
    m_tilde <- as.vector((diag(length(gene_space)) - P_F0) %*% m_null)
    a_raw <- as.vector(U8 %*% t(U8) %*% m_tilde)   # primary d=8 null
    nullE[b] <- sum(a_raw^2) / sum(m_tilde^2)
  }
  obsE8 <- obs_tab[d == 8 & mechanism == j]$E_observed
  null_full[[j]] <- nullE
  null_summary[[j]] <- data.table(
    mechanism = j, n_genes = set_size, observed_E_d8 = obsE8,
    null_mean = mean(nullE), null_sd = sd(nullE),
    null_q95 = q_null(nullE, 0.95), null_q99 = q_null(nullE, 0.99),
    empirical_P = p_emp(obsE8, nullE),
    passes_q99 = obsE8 > q_null(nullE, 0.99),
    passes_P01 = p_emp(obsE8, nullE) <= 0.01
  )
  fwrite(data.table(replicate = seq_len(B), E = nullE),
         file.path(ROOT, "13_nulls", paste0("mechanism_embedding_null_", j, ".tsv")), sep = "\t")
}
null_sum_tab <- rbindlist(null_summary)
fwrite(null_sum_tab, file.path(ROOT, "13_nulls", "mechanism_embedding_null_summary.tsv"), sep = "\t")
saveRDS(null_full, file.path(ROOT, "13_nulls", "mechanism_embedding_null_full.rds"))
log_msg("COMPLETE 04: embedding nulls done (B=", B, ")")
