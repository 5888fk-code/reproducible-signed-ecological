# 09_trajectory_nulls.R - Phase III: trajectory order-statistic nulls
source("R/00_shared.R")
suppressPackageStartupMessages({ library(igraph) })
log_msg("START 09 trajectory nulls")

score_store <- readRDS(file.path(ROOT, "06_discovery_spatial_reproducibility", "discovery_mechanism_scores.rds"))
mech_names <- colnames(score_store[[1]]$scores[["8"]])
spot_scores <- fread(file.path(ROOT, "08_discovery_trajectory", "trajectory_spot_scores.tsv"))
pt_full <- spot_scores$pseudotime
Z_all <- as.matrix(spot_scores[, mech_names, with = FALSE])
sec_of <- spot_scores$section

tbins <- cut(pt_full, breaks = 100, labels = FALSE)
peak_of <- function(Zp, j) {
  d <- data.table(tb = tbins, s = Zp[, j])
  dd <- d[!is.na(tb), .(E = mean(s, na.rm = TRUE)), by = tb]
  mean(pt_full[tbins == dd$tb[which.max(dd$E)]], na.rm = TRUE)
}
peak_stat <- function(Zp) {
  peak_t <- numeric(length(mech_names))
  for (j in seq_along(mech_names)) peak_t[j] <- peak_of(Zp, j)
  c(spread = max(peak_t) - min(peak_t), mean_pairwise_D = mean(dist(peak_t)))
}
obs_stat <- peak_stat(Z_all)
obs_peaks <- sapply(seq_along(mech_names), function(j) peak_of(Z_all, j))
names(obs_peaks) <- mech_names

set_seed("trajectory_null")
B <- cfg$B_trajectory_null

# ---- Null V1: permute mechanism labels (column permutation); per-mechanism peak position ----
null_v1_peaks <- matrix(NA_real_, B, length(mech_names), dimnames = list(NULL, mech_names))
for (b in seq_len(B)) {
  Zp <- Z_all[, sample(mech_names)]
  for (j in seq_along(mech_names)) null_v1_peaks[b, j] <- peak_of(Zp, j)
}
v1_rows <- list()
for (j in seq_along(mech_names)) {
  v1_rows[[j]] <- data.table(
    null_type = "label_permutation", statistic = paste0("peak_", mech_names[j]),
    observed = obs_peaks[j],
    null_q95 = q_null(null_v1_peaks[, j], 0.95), null_q99 = q_null(null_v1_peaks[, j], 0.99),
    empirical_P = p_emp(obs_peaks[j], null_v1_peaks[, j])
  )
}

# ---- Null V2: spatially permute score vectors within section (preserve within-spot covariance) ----
null_v2 <- matrix(NA_real_, B, 2, dimnames = list(NULL, c("spread", "mean_pairwise_D")))
sec_idx <- split(seq_len(nrow(Z_all)), sec_of)
for (b in seq_len(B)) {
  Zp <- Z_all
  for (sec in names(sec_idx)) {
    ix <- sec_idx[[sec]]
    Zp[ix, ] <- Z_all[sample(ix), ]
  }
  null_v2[b, ] <- peak_stat(Zp)
}
# ---- Null V3 (secondary): degree-preserving graph rewiring, B=100 ----
B3 <- 100L
traj <- readRDS(file.path(ROOT, "08_discovery_trajectory", "trajectory_graph.rds"))
g <- traj$graph
null_v3 <- matrix(NA_real_, B3, 2, dimnames = list(NULL, c("spread", "mean_pairwise_D")))
for (b in seq_len(B3)) {
  gw <- igraph::rewire(g, with = keeping_degseq(niter = nrow(traj$edge_list) * 5))
  gw <- delete_vertices(gw, which(components(gw)$membership != which.max(components(gw)$csize)))
  A <- as_adjacency_matrix(gw, sparse = TRUE)
  L <- Matrix::Diagonal(x = Matrix::rowSums(A)) - A
  v <- RSpectra::eigs_sym(L, k = 4, which = "SM", opts = list(retvec = TRUE))
  keep_r <- which(v$values > 1e-8)
  if (length(keep_r) == 0) next
  n_r <- vcount(gw)
  t_rew <- rank(v$vectors[, keep_r[1]]) / n_r
  tb_rew <- cut(t_rew, breaks = 100, labels = FALSE)
  pk <- numeric(length(mech_names))
  for (j in seq_along(mech_names)) {
    d <- data.table(tb = tb_rew, s = Z_all[, j])
    dd <- d[!is.na(tb), .(E = mean(s, na.rm = TRUE)), by = tb]
    pk[j] <- mean(t_rew[tb_rew == dd$tb[which.max(dd$E)]], na.rm = TRUE)
  }
  null_v3[b, ] <- c(max(pk) - min(pk), mean(dist(pk)))
}

sum_rows <- v1_rows
for (nt in c("spatial_permutation_within_section", "degree_preserving_rewiring")) {
  nv <- if (nt == "spatial_permutation_within_section") null_v2 else null_v3
  for (st in c("spread", "mean_pairwise_D")) {
    sum_rows[[length(sum_rows) + 1]] <- data.table(
      null_type = nt, statistic = st, observed = obs_stat[[st]],
      null_q95 = q_null(nv[, st], 0.95), null_q99 = q_null(nv[, st], 0.99),
      empirical_P = p_emp(obs_stat[[st]], nv[, st])
    )
  }
}
sum_tab <- rbindlist(sum_rows)
fwrite(sum_tab, file.path(ROOT, "08_discovery_trajectory", "trajectory_null_summary.tsv"), sep = "\t")

null_tab <- rbind(
  data.table(null_type = "label_permutation", replicate = rep(seq_len(B), length(mech_names)),
             mechanism = rep(mech_names, each = B), peak = as.vector(null_v1_peaks),
             spread = NA_real_, mean_pairwise_D = NA_real_),
  data.table(null_type = "spatial_permutation_within_section", replicate = seq_len(B),
             mechanism = NA_character_, peak = NA_real_,
             spread = null_v2[, "spread"], mean_pairwise_D = null_v2[, "mean_pairwise_D"]),
  data.table(null_type = "degree_preserving_rewiring", replicate = seq_len(B3),
             mechanism = NA_character_, peak = NA_real_,
             spread = null_v3[, "spread"], mean_pairwise_D = null_v3[, "mean_pairwise_D"])
)
fwrite(null_tab, file.path(ROOT, "13_nulls", "trajectory_null.tsv"), sep = "\t")
log_msg("COMPLETE 09: trajectory nulls (V1 per-mechanism peaks B=", B, "; V2 B=", B, "; V3 B=", B3, ")")