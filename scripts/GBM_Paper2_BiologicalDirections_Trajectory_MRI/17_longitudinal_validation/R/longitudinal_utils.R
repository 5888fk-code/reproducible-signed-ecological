# longitudinal_utils.R - shared utilities for the longitudinal validation
configured_libs <- Sys.getenv("R_LIBS", unset = "")
if (nzchar(configured_libs)) {
  configured_libs <- strsplit(configured_libs, .Platform$path.sep, fixed = TRUE)[[1]]
  .libPaths(c(configured_libs[nzchar(configured_libs)], .Library))
}
suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
  library(digest)
  library(Matrix)
})

LV <- "."
P2 <- ".."   # paper2 root; keep relative paths to avoid Windows locale corruption
FREEZE <- file.path(P2, "02_freeze")
seeds <- yaml::read_yaml(file.path(LV, "00_config", "random_seeds.yml"))

mech_names <- c("VASCULAR", "HYPOXIA", "IMMUNE", "ECM", "NEURAL", "REACTIVE")

log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste0(...))
  cat(msg, "\n")
  dir.create(file.path(LV, "logs"), showWarnings = FALSE, recursive = TRUE)
  cat(msg, "\n", file = file.path(LV, "logs", "longitudinal_pipeline.log"), append = TRUE)
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256")
sha256_string <- function(x) digest::digest(object = x, algo = "sha256")

q_null <- function(null, q) as.numeric(quantile(null, q, na.rm = TRUE, names = FALSE))
p_emp_ge <- function(obs, null) (1 + sum(null >= obs, na.rm = TRUE)) / (length(null) + 1)
p_emp_le <- function(obs, null) (1 + sum(null <= obs, na.rm = TRUE)) / (length(null) + 1)

# ---- frozen Paper 2 objects ----
load_frozen_directions <- function() {
  a_list <- readRDS(file.path(FREEZE, "anchored_mechanism_directions.rds"))
  a8 <- a_list[["8"]]
  a7 <- a_list[["7"]]
  a9 <- a_list[["9"]]
  list(d8 = a8, d7 = a7, d9 = a9, genes = rownames(a8), mech = colnames(a8))
}

load_frozen_coupling <- function() {
  cm <- fread(file.path(P2, "07_discovery_coupling_geometry", "consensus_coupling_matrix.tsv"))
  W <- as.matrix(cm[, -1, with = FALSE])
  rownames(W) <- colnames(W) <- cm$mechanism_i
  W[mech_names, mech_names]
}

load_frozen_gene_sets <- function() {
  gs <- fread(file.path(FREEZE, "mechanism_direction_gene_sets.tsv"))
  split(gs$gene, gs$direction)[mech_names]
}

# ---- robust z-scaling (label-blind) ----
robust_z <- function(x) {
  med <- median(x, na.rm = TRUE)
  mad <- mad(x, na.rm = TRUE)
  if (!is.finite(mad) || mad == 0) mad <- sd(x, na.rm = TRUE)
  if (!is.finite(mad) || mad == 0) return(rep(0, length(x)))
  (x - med) / (1.4826 * mad)
}

# ---- mechanism scoring at sample level ----
score_mechanisms <- function(X, a_j, genes) {
  # X: matrix genes x samples (already robust-z scaled); a_j: matrix genes x 6
  g <- intersect(rownames(X), rownames(a_j))
  Ag <- a_j[g, , drop = FALSE]
  Xg <- X[g, , drop = FALSE]
  num <- crossprod(Ag, Xg)          # n_mech x n_samples
  den <- colSums(abs(Ag))           # per mechanism |a| sum in common genes
  S <- num / matrix(den, nrow = nrow(num), ncol = ncol(num), byrow = FALSE)
  rownames(S) <- colnames(a_j)
  list(S = S, genes_used = g, coverage = den / colSums(abs(a_j)))
}

# ---- direction concentration ----
concentration <- function(delta_mat) {
  # delta_mat: patients x 6
  nrm <- sqrt(rowSums(delta_mat^2))
  hat <- delta_mat / pmax(nrm, 1e-12)
  zero <- nrm == 0
  r <- colMeans(hat[!zero, , drop = FALSE])
  list(R = sqrt(sum(r^2)), r = r, hat = hat, zero_patients = rownames(delta_mat)[zero])
}

unit_rows <- function(delta_mat) {
  nrm <- sqrt(rowSums(delta_mat^2))
  nz <- is.finite(nrm) & nrm > 0
  list(
    hat = delta_mat[nz, , drop = FALSE] / nrm[nz],
    nonzero = nz,
    norms = nrm
  )
}

# ---- sign-flip null (exact if 2^N <= 1,048,576, else MC) ----
signflip_null <- function(delta_mat, B_mc = 100000, seed_key = "gse254145_signflip") {
  N <- nrow(delta_mat)
  if (N < 2) return(list(R_null = NA_real_, P = NA_real_, B = 0))
  nrm <- sqrt(rowSums(delta_mat^2))
  nz <- nrm > 0
  # The observed concentration is defined from unit patient directions, so the
  # sign-flip null must use those same unit directions (not raw deltas).
  d <- delta_mat[nz, , drop = FALSE] / nrm[nz]
  Nn <- nrow(d)
  if (Nn < 2) return(list(R_null = NA_real_, P = NA_real_, B = 0))
  obs <- concentration(d)$R
  if (2^Nn <= 1048576) {
    flips <- as.matrix(expand.grid(rep(list(c(-1, 1)), Nn)))
    R_null <- apply(flips, 1, function(eta) {
      r <- colMeans(d * eta)
      sqrt(sum(r^2))
    })
    tol <- sqrt(.Machine$double.eps) * max(1, abs(obs))
    P <- mean(R_null >= obs - tol)
    list(R_null = R_null, P = P, B = length(R_null), exact = TRUE)
  } else {
    set.seed(as.numeric(seeds[[seed_key]]) %% .Machine$integer.max)
    R_null <- numeric(B_mc)
    for (b in seq_len(B_mc)) {
      eta <- sample(c(-1, 1), Nn, replace = TRUE)
      r <- colMeans(d * eta)
      R_null[b] <- sqrt(sum(r^2))
    }
    P <- (1 + sum(R_null >= obs)) / (B_mc + 1)
    list(R_null = R_null, P = P, B = B_mc, exact = FALSE)
  }
}

# ---- one-sided sign-flip test for alignment with a fixed transition direction ----
alignment_signflip_null <- function(delta_mat, t_star, B_mc = 100000,
                                    seed_key = "gse254145_signflip") {
  ur <- unit_rows(delta_mat)
  d <- ur$hat
  Nn <- nrow(d)
  if (Nn < 2) return(list(alignment_null = NA_real_, P = NA_real_, B = 0))
  t_star <- t_star / sqrt(sum(t_star^2))
  align_stat <- function(x) {
    r <- colMeans(x)
    if (sqrt(sum(r^2)) <= 1e-12) return(0)
    cos_sim(r, t_star)
  }
  obs <- align_stat(d)
  if (2^Nn <= 1048576) {
    flips <- as.matrix(expand.grid(rep(list(c(-1, 1)), Nn)))
    alignment_null <- apply(flips, 1, function(eta) align_stat(d * eta))
    exact <- TRUE
  } else {
    set.seed(as.numeric(seeds[[seed_key]]) %% .Machine$integer.max)
    alignment_null <- numeric(B_mc)
    for (b in seq_len(B_mc)) {
      eta <- sample(c(-1, 1), Nn, replace = TRUE)
      alignment_null[b] <- align_stat(d * eta)
    }
    exact <- FALSE
  }
  tol <- sqrt(.Machine$double.eps) * max(1, abs(obs))
  P <- if (exact) mean(alignment_null >= obs - tol) else
    (1 + sum(alignment_null >= obs - tol)) / (length(alignment_null) + 1)
  list(alignment_null = alignment_null, observed = obs, P = P,
       B = length(alignment_null), exact = exact)
}

# ---- leave-one-patient-out direction stability ----
lopo_stability <- function(delta_mat, t_star) {
  pats <- rownames(delta_mat)
  out <- list()
  for (p in pats) {
    keep <- setdiff(pats, p)
    d <- delta_mat[keep, , drop = FALSE]
    nrm <- sqrt(rowSums(d^2))
    r <- colMeans(d[nrm > 0, , drop = FALSE] / pmax(nrm[nrm > 0], 1e-12))
    t_o <- r / sqrt(sum(r^2))
    out[[p]] <- list(cos = sum(t_o * t_star), t = t_o)
  }
  out
}

# ---- alignment helpers ----
cos_sim <- function(u, v) sum(u * v) / (sqrt(sum(u^2)) * sqrt(sum(v^2)))

# ---- signed Laplacian ----
signed_laplacian_Q <- function(W, delta_p) {
  D <- diag(colSums(abs(W)))
  Ls <- D - W
  Qp <- as.numeric(t(delta_p) %*% Ls %*% delta_p)
  Qp / sum(delta_p^2)
}

# ---- edge compatibility ----
edge_compatibility <- function(W, delta_p) {
  pairs <- combn(colnames(W), 2)
  num <- 0; den <- 0
  for (k in seq_len(ncol(pairs))) {
    i <- pairs[1, k]; j <- pairs[2, k]
    w <- abs(W[i, j])
    K <- sign(W[i, j]) * sign(delta_p[i] * delta_p[j])
    if (!is.na(K)) { num <- num + w * K; den <- den + w }
  }
  num / max(den, 1e-12)
}

# ---- audit trail ----
audit_log <- function(script, dataset, phase, input_path = "", input_sha256 = "",
                      output_path = "", output_sha256 = "", n_patients = "", n_pairs = "",
                      mechanism_coverage = "", seed = "", status = "OK", notes = "") {
  dir.create(file.path(LV, "logs"), showWarnings = FALSE, recursive = TRUE)
  ap <- file.path(LV, "logs", "longitudinal_audit_trail.tsv")
  row <- data.table(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    script = script, dataset = dataset, phase = phase,
    input_path = input_path, input_sha256 = input_sha256,
    output_path = output_path, output_sha256 = output_sha256,
    n_patients = n_patients, n_pairs = n_pairs,
    mechanism_coverage = mechanism_coverage, seed = seed,
    status = status, notes = notes
  )
  if (!file.exists(ap)) {
    fwrite(row, ap, sep = "\t")
  } else {
    fwrite(row, ap, sep = "\t", append = TRUE)
  }
}

# ---- set seed helper ----
set_seed <- function(key) set.seed(as.numeric(seeds[[key]]) %% .Machine$integer.max)
