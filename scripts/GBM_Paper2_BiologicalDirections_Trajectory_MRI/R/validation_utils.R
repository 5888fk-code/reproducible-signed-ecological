# validation_utils.R - shared frozen validation pipeline (A/B)
# Applies the frozen Paper 2 representation to an external cohort without refitting.
source("R/00_shared.R")

load_validation_sections <- function(path) {
  x <- readRDS(path)
  if (is.list(x) && !is.null(names(x)) && all(vapply(x, is.list, logical(1)))) {
    out <- list()
    for (nm in names(x)) {
      e <- x[[nm]]
      out[[nm]] <- list(
        section_id = e$section_id, patient_id = e$patient_id,
        mat = e$mat, coords = as.data.table(e$coords)
      )
    }
    out
  } else x
}

preprocess_validation <- function(secs, eligible, v_frozen, a_frozen_d8, a_d7, a_d9, min_genes) {
  # returns list per section: z, F0, residual, scores (d7/8/9), coords, coverage
  out <- list()
  for (nm in names(secs)) {
    s <- secs[[nm]]
    mat <- s$mat
    g <- intersect(eligible, rownames(mat))
    if (length(g) < min_genes) next
    coords_s <- s$coords[barcode %in% colnames(mat)]
    mat_g <- mat[g, , drop = FALSE]
    z <- section_z(mat_g)
    vg <- v_frozen[g]
    F0 <- as.vector(vg %*% z) / sum(abs(vg))
    R <- residualize_section(z, F0)
    # mechanism scores for d = 8, 7, 9 (frozen directions restricted to common genes)
    scores <- list()
    for (dn in names(a_frozen_d8)) {
      a <- a_frozen_d8[[dn]][g, , drop = FALSE]
      scores[[dn]] <- t(t(a) %*% R)
    }
    out[[nm]] <- list(
      section_id = s$section_id, patient_id = s$patient_id,
      z = z, F0 = F0, residual = R, scores = scores, coords = coords_s,
      n_genes_common = length(g), coverage_frac = length(g) / length(eligible)
    )
  }
  out
}

validation_spatial_metrics <- function(secs, k = 6) {
  rows <- list()
  mech_names <- colnames(secs[[1]]$scores[["8"]])
  for (nm in names(secs)) {
    s <- secs[[nm]]
    xy <- as.matrix(s$coords[, .(pxl_row, pxl_col)])
    A <- build_knn_graph(xy, k = k)
    for (j in mech_names) {
      zj <- s$scores[["8"]][, j]
      rows[[length(rows) + 1]] <- data.table(
        section_id = s$section_id, patient_id = s$patient_id, mechanism = j,
        Moran_k6 = if (is.null(A)) NA_real_ else morans_I(zj, A),
        n_spots = length(zj)
      )
    }
  }
  rbindlist(rows)
}

validation_coupling <- function(secs) {
  mech_names <- colnames(secs[[1]]$scores[["8"]])
  patients <- unique(vapply(secs, function(s) s$patient_id, character(1)))
  mats <- list()
  for (p in patients) {
    idx <- which(vapply(secs, function(s) s$patient_id == p, logical(1)))
    Z <- do.call(rbind, lapply(idx, function(i) secs[[i]]$scores[["8"]]))
    mats[[p]] <- cor(Z, method = "spearman")
  }
  mats
}

coupling_similarity_to <- function(mats_val, mats_disc, mech_names) {
  # Spearman correlation of upper-triangular consensus entries (fixed metric)
  arr_v <- array(unlist(mats_val), dim = c(length(mech_names), length(mech_names), length(mats_val)),
                 dimnames = list(mech_names, mech_names, names(mats_val)))
  arr_d <- array(unlist(mats_disc), dim = c(length(mech_names), length(mech_names), length(mats_disc)),
                 dimnames = list(mech_names, mech_names, names(mats_disc)))
  cons_v <- apply(arr_v, c(1, 2), median)
  cons_d <- apply(arr_d, c(1, 2), median)
  uv <- cons_v[upper.tri(cons_v)]; ud <- cons_d[upper.tri(cons_d)]
  list(similarity = cor(uv, ud, method = "spearman"), consensus_val = cons_v, consensus_disc = cons_d)
}

validation_trajectory <- function(secs, score_store_secs = NULL) {
  # Frozen trajectory method applied to validation cohort (orientation-free).
  mech_names <- colnames(secs[[1]]$scores[["8"]])
  rows <- list(); meta <- list()
  for (si in seq_along(secs)) {
    s <- secs[[si]]
    S <- s$scores[["8"]]
    rows[[si]] <- S
    meta[[si]] <- data.table(spot = rownames(S), patient = s$patient_id, section = s$section_id,
                             x = s$coords$pxl_row, y = s$coords$pxl_col)
  }
  Z_all <- do.call(rbind, rows); meta_all <- rbindlist(meta)
  if (nrow(Z_all) < 100) return(NULL)
  Z_std <- scale(Z_all); Z_std[!is.finite(Z_std)] <- 0; Z_std <- unname(Z_std)
  n <- nrow(Z_std)
  edges <- list(); all_d <- numeric()
  sec_ix <- split(seq_len(n), meta_all$section)
  for (sec in names(sec_ix)) {
    ix <- sec_ix[[sec]]
    if (length(ix) < 2) next
    xy <- as.matrix(meta_all[ix, .(x, y)])
    nn_sp <- FNN::get.knn(xy, k = min(6L, length(ix) - 1))
    i <- rep(seq_along(ix), each = ncol(nn_sp$nn.index))
    j <- as.vector(t(nn_sp$nn.index))
    keep <- i != j & !is.na(j); i <- i[keep]; j <- j[keep]
    d2 <- rowSums((Z_std[ix[i], , drop = FALSE] - Z_std[ix[j], , drop = FALSE])^2)
    edges[[sec]] <- cbind(ix[i], ix[j]); all_d <- c(all_d, sqrt(d2))
  }
  sigma <- median(all_d); if (!is.finite(sigma) || sigma <= 0) sigma <- 1
  w_sp <- exp(-all_d^2 / (2 * sigma^2))
  nn_all <- FNN::get.knn(Z_std, k = 16)
  cs_edges <- list(); cs_w <- list()
  for (r in seq_len(n)) {
    cand <- nn_all$nn.index[r, ]
    cand <- cand[!is.na(cand) & cand != r]
    other <- cand[meta_all$section[cand] != meta_all$section[r]]
    if (length(other) == 0) next
    other <- other[seq_len(min(4L, length(other)))]
    d2 <- rowSums((t(t(Z_std[other, , drop = FALSE]) - Z_std[r, ]))^2)
    cs_edges[[r]] <- cbind(r, other); cs_w[[r]] <- 0.25 * exp(-d2 / (2 * sigma^2))
  }
  edge_mat <- do.call(rbind, c(edges, unname(cs_edges)))
  w_vec <- c(w_sp, unlist(cs_w))
  g <- graph_from_edgelist(edge_mat, directed = FALSE)
  E(g)$weight <- w_vec
  g <- simplify(g, edge.attr.comb = list(weight = "mean"))
  comp <- components(g)
  big <- which(comp$membership == which.max(comp$csize))
  A <- as_adjacency_matrix(induced_subgraph(g, big), sparse = TRUE, attr = "weight")
  L <- Matrix::Diagonal(x = Matrix::rowSums(A)) - A
  Ls <- Matrix::Diagonal(x = 1 / sqrt(pmax(Matrix::rowSums(A), 1e-9))) %*% L %*% Matrix::Diagonal(x = 1 / sqrt(pmax(Matrix::rowSums(A), 1e-9)))
  ev <- RSpectra::eigs_sym(Ls, k = 10, which = "SM", opts = list(retvec = TRUE))
  keep_eig <- which(ev$values > 1e-8)
  if (length(keep_eig) == 0) return(NULL)
  emb <- ev$vectors[, keep_eig[seq_len(min(3, length(keep_eig)))], drop = FALSE]
  pc <- principal_curve(as.matrix(emb), trace = FALSE, maxit = 3)
  pt <- rep(NA_real_, n); pt[big] <- pc$lambda
  # peak positions
  tb <- cut(pt, breaks = 100, labels = FALSE)
  peak_t <- numeric(length(mech_names)); names(peak_t) <- mech_names
  for (j in seq_along(mech_names)) {
    d <- data.table(tb = tb, s = Z_all[, j])
    dd <- d[!is.na(tb), .(E = mean(s, na.rm = TRUE)), by = tb]
    peak_t[j] <- mean(pt[tb == dd$tb[which.max(dd$E)]], na.rm = TRUE)
  }
  list(pseudotime = pt, peaks = peak_t, spot_meta = meta_all)
}

peak_order_consistency <- function(peaks_disc, peaks_val, mech_names) {
  # proportion of pair orderings consistent modulo global reversal
  pairs <- combn(mech_names, 2)
  d <- peaks_disc[mech_names]; v <- peaks_val[mech_names]
  # choose global orientation by majority of pair sign matches
  s_obs <- sapply(seq_len(ncol(pairs)), function(k) sign(d[pairs[1, k]] - d[pairs[2, k]]))
  s_val <- sapply(seq_len(ncol(pairs)), function(k) sign(v[pairs[1, k]] - v[pairs[2, k]]))
  flip <- mean(s_obs == s_val) < 0.5
  if (flip) s_val <- -s_val
  mean(s_obs == s_val)
}