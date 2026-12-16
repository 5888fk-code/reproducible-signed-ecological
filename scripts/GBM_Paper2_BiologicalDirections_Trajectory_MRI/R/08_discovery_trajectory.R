# 08_discovery_trajectory.R - Phase III: orientation-free spatially constrained trajectory
source("R/00_shared.R")
suppressPackageStartupMessages({ library(RSpectra); library(princurve); library(igraph) })
log_msg("START 08 discovery trajectory")

score_store <- readRDS(file.path(ROOT, "06_discovery_spatial_reproducibility", "discovery_mechanism_scores.rds"))
mech_names <- colnames(score_store[[1]]$scores[["8"]])
root_rule <- yaml::read_yaml(file.path(ROOT, "02_freeze", "trajectory_root_rule.yml"))
stopifnot(identical(root_rule$trajectory_orientation, "UNIDENTIFIED"))

# ---- pooled standardized scores ----
rows <- list()
sec_meta <- list()
for (si in seq_along(score_store)) {
  s <- score_store[[si]]
  S <- s$scores[["8"]]
  rows[[si]] <- S
  sec_meta[[si]] <- data.table(
    spot = rownames(S), patient = s$patient, section = s$section, cohort = s$cohort,
    x = s$coords$pxl_row, y = s$coords$pxl_col
  )
}
Z_all <- do.call(rbind, rows)
meta_all <- rbindlist(sec_meta)
stopifnot(identical(rownames(Z_all), meta_all$spot))
Z_std <- scale(Z_all, center = TRUE, scale = TRUE)
Z_std[!is.finite(Z_std)] <- 0
Z_std <- unname(Z_std)
n <- nrow(Z_std)
log_msg("pooled spots:", n)

# ---- spatially constrained score-weighted graph ----
# Within-section edges = section-level spatial kNN (k=6), weighted by mechanism-score
# similarity (Gaussian kernel). Cross-section edges = score-space kNN (k=4) between
# ecologically similar spots of different sections, damped weight (connects the
# cohort-level ecological ordering while spatial edges anchor local tissue structure).
edges <- list(); weights <- list()
sec_ix <- split(seq_len(n), meta_all$section)
all_d <- numeric()
for (sec in names(sec_ix)) {
  ix <- sec_ix[[sec]]
  if (length(ix) < 2) next
  xy <- as.matrix(meta_all[ix, .(x, y)])
  nn_sp <- FNN::get.knn(xy, k = min(root_rule$spatial_knn_k, length(ix) - 1))
  i <- rep(seq_along(ix), each = ncol(nn_sp$nn.index))
  j <- as.vector(t(nn_sp$nn.index))
  keep <- i != j & !is.na(j)
  i <- i[keep]; j <- j[keep]
  d2 <- rowSums((Z_std[ix[i], , drop = FALSE] - Z_std[ix[j], , drop = FALSE])^2)
  edges[[sec]] <- cbind(ix[i], ix[j])
  all_d <- c(all_d, sqrt(d2))
}
sigma <- median(all_d)
if (!is.finite(sigma) || sigma <= 0) sigma <- 1
w_sp <- exp(-all_d^2 / (2 * sigma^2))
w_list <- split(w_sp, rep(names(sec_ix), vapply(edges, nrow, integer(1))))
# cross-section score-space links (k=4 nearest in other sections)
nn_all <- FNN::get.knn(Z_std, k = 16)
cs_edges <- list(); cs_w <- list()
for (r in seq_len(n)) {
  cand <- nn_all$nn.index[r, ]
  cand <- cand[!is.na(cand) & cand != r]
  other <- cand[meta_all$section[cand] != meta_all$section[r]]
  if (length(other) == 0) next
  other <- other[seq_len(min(4L, length(other)))]
  d2 <- rowSums((t(t(Z_std[other, , drop = FALSE]) - Z_std[r, ]))^2)
  cs_edges[[r]] <- cbind(r, other)
  cs_w[[r]] <- 0.25 * exp(-d2 / (2 * sigma^2))
}
edge_mat <- do.call(rbind, c(unname(edges), unname(cs_edges)))
w_vec <- c(unlist(w_list), unlist(cs_w))
g <- graph_from_edgelist(edge_mat, directed = FALSE)
E(g)$weight <- w_vec
g <- simplify(g, edge.attr.comb = list(weight = "mean"))
comp <- components(g)
log_msg("trajectory graph: n_edges=", nrow(edge_mat), " largest component:", max(comp$csize))
# keep largest connected component
big <- which(comp$membership == which.max(comp$csize))
g_big <- induced_subgraph(g, big)
saveRDS(list(graph = g, edge_list = edge_mat, weight = w_vec, component = comp, largest = big),
        file.path(ROOT, "08_discovery_trajectory", "trajectory_graph.rds"))

# ---- diffusion embedding on largest component ----
A <- as_adjacency_matrix(g_big, sparse = TRUE, attr = "weight")
D <- Matrix::Diagonal(x = Matrix::rowSums(A))
L <- D - A
L_sym <- Matrix::Diagonal(x = 1 / sqrt(pmax(Matrix::rowSums(A), 1e-9))) %*% L %*% Matrix::Diagonal(x = 1 / sqrt(pmax(Matrix::rowSums(A), 1e-9)))
ev <- RSpectra::eigs_sym(L_sym, k = 10, which = "SM", opts = list(retvec = TRUE))
keep_eig <- which(ev$values > 1e-8)
emb <- ev$vectors[, keep_eig[seq_len(min(3, length(keep_eig)))], drop = FALSE]
log_msg("diffusion embedding done; eigenvalues:", paste(round(ev$values, 4), collapse = ", "))

# ---- principal curve backbone (1-D, orientation-free) ----
pc <- principal_curve(as.matrix(emb), smoother = "smooth.spline", trace = FALSE, maxit = 5)
pseudotime <- pc$lambda
names(pseudotime) <- big
# pseudotime is defined only up to reversal -> keep as is (reversal-invariant quantities only)
pt_full <- rep(NA_real_, n)
pt_full[big] <- pseudotime

spot_scores <- data.table(spot = meta_all$spot, patient = meta_all$patient, section = meta_all$section,
                          cohort = meta_all$cohort, pseudotime = pt_full)
for (j in mech_names) spot_scores[[j]] <- Z_all[, j]
fwrite(spot_scores, file.path(ROOT, "08_discovery_trajectory", "trajectory_spot_scores.tsv"), sep = "\t")
saveRDS(pc, file.path(ROOT, "08_discovery_trajectory", "principal_curve.rds"))

# ---- mechanism peak positions (reversal-invariant separation) ----
tq <- quantile(pt_full, c(0.02, 0.98), na.rm = TRUE)
tbins <- cut(pt_full, breaks = 100, labels = FALSE)
peak_rows <- list()
for (j in mech_names) {
  d <- data.table(tb = tbins, s = Z_all[, j])
  dd <- d[!is.na(tb), .(E_s = mean(s, na.rm = TRUE)), by = tb]
  peak_tb <- dd$tb[which.max(dd$E_s)]
  peak_t <- mean(pt_full[tbins == peak_tb], na.rm = TRUE)
  peak_rows[[j]] <- data.table(mechanism = j, peak_pseudotime = peak_t, peak_bin = peak_tb)
}
peak_tab <- rbindlist(peak_rows)
fwrite(peak_tab, file.path(ROOT, "08_discovery_trajectory", "mechanism_peak_positions.tsv"), sep = "\t")

# pairwise separation D_ij = |Peak_i - Peak_j| (reversal-invariant)
pairs <- combn(mech_names, 2)
d_rows <- list()
for (k in seq_len(ncol(pairs))) {
  i <- pairs[1, k]; j <- pairs[2, k]
  d_rows[[k]] <- data.table(
    mechanism_i = i, mechanism_j = j,
    peak_i = peak_tab[mechanism == i]$peak_pseudotime,
    peak_j = peak_tab[mechanism == j]$peak_pseudotime,
    D_ij = abs(peak_tab[mechanism == i]$peak_pseudotime - peak_tab[mechanism == j]$peak_pseudotime)
  )
}
sep_tab <- rbindlist(d_rows)
fwrite(sep_tab, file.path(ROOT, "08_discovery_trajectory", "pairwise_peak_separation.tsv"), sep = "\t")

# ---- per-patient order consistency (up to reversal) ----
# For each patient, compute the mechanism peak order along a patient-level backbone.
pat_order <- list()
for (p in unique(meta_all$patient)) {
  ix <- which(meta_all$patient == p)
  if (length(ix) < 50) next
  Zp <- Z_std[ix, , drop = FALSE]
  colnames(Zp) <- mech_names
  nn_p <- FNN::get.knn(Zp, k = min(10, length(ix) - 1))
  edges_p <- do.call(rbind, lapply(seq_len(nrow(Zp)), function(r) {
    j <- nn_p$nn.index[r, ]
    j <- j[!is.na(j) & j != r]
    if (length(j)) cbind(r, j) else NULL
  }))
  if (is.null(edges_p) || nrow(edges_p) == 0) next
  gp <- graph_from_edgelist(edges_p, directed = FALSE)
  gp <- simplify(gp)
  cp <- components(gp)
  big_p <- which(cp$membership == which.max(cp$csize))
  if (length(big_p) < 50) next
  Ap <- as_adjacency_matrix(induced_subgraph(gp, big_p), sparse = TRUE)
  Dp <- Matrix::Diagonal(x = Matrix::rowSums(Ap))
  Lp <- Dp - Ap
  Lps <- Matrix::Diagonal(x = 1 / sqrt(pmax(Matrix::rowSums(Ap), 1e-9))) %*% Lp %*% Matrix::Diagonal(x = 1 / sqrt(pmax(Matrix::rowSums(Ap), 1e-9)))
  evp <- RSpectra::eigs_sym(Lps, k = 5, which = "SM", opts = list(retvec = TRUE))
  keep_p <- which(evp$values > 1e-8)
  if (length(keep_p) == 0) next
  pcp <- principal_curve(as.matrix(evp$vectors[, keep_p[seq_len(min(3, length(keep_p)))], drop = FALSE]), trace = FALSE, maxit = 3)
  t_p <- pcp$lambda
  tp <- rep(NA_real_, nrow(Zp)); tp[big_p] <- t_p
  qp <- quantile(tp, c(0.05, 0.95), na.rm = TRUE)
  binc <- cut(tp, breaks = 30, labels = FALSE)
  peakp <- sapply(mech_names, function(j) {
    d2 <- data.table(b = binc, s = Zp[, j])
    d2 <- d2[!is.na(b)]
    dd2 <- d2[, .(E = mean(s)), by = b]
    dd2$b[which.max(dd2$E)]
  })
  pat_order[[p]] <- peakp
}
ord_tab <- rbindlist(lapply(names(pat_order), function(p) {
  data.table(patient = p, t(pat_order[[p]]))
}), fill = TRUE)
fwrite(ord_tab, file.path(ROOT, "08_discovery_trajectory", "patient_peak_bins.tsv"), sep = "\t")

# order consistency up to reversal for each pair: proportion of patients where
# sign(peak_i - peak_j) is consistent OR opposite (modulo reversal), i.e., the
# patient-specific absolute separation direction is consistent.
cons_rows <- list()
for (k in seq_len(ncol(pairs))) {
  i <- pairs[1, k]; j <- pairs[2, k]
  vals <- sapply(pat_order, function(v) if (i %in% names(v) && j %in% names(v)) sign(v[i] - v[j]) else NA_real_)
  vals <- vals[!is.na(vals)]
  if (length(vals) == 0) next
  frac_pos <- mean(vals == 1, na.rm = TRUE)
  cons_rows[[k]] <- data.table(
    mechanism_i = i, mechanism_j = j,
    n_patients = length(vals),
    frac_i_after_j = frac_pos,
    frac_j_after_i = 1 - frac_pos,
    consistency_modulo_reversal = max(frac_pos, 1 - frac_pos),
    peak_separation_cohort = sep_tab[mechanism_i == i & mechanism_j == j]$D_ij
  )
}
cons_tab <- rbindlist(cons_rows)
fwrite(cons_tab, file.path(ROOT, "08_discovery_trajectory", "pairwise_order_consistency.tsv"), sep = "\t")
log_msg("COMPLETE 08: trajectory backbone + peak positions + patient order consistency")