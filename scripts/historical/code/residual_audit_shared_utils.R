# audit_shared_utils.R
# Shared helpers for the discovery-factor degeneracy / optimal-K audit (12A-12O).
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(yaml)
  library(jsonlite)
  library(digest)
  library(psych)
  library(GPArotation)
  library(MASS)
})

# Resolve paths from the archived project instead of the removed source tree.
# All audit entry points are run with this project directory as working dir.
AUDIT_ROOT <- normalizePath(".", winslash = "/", mustWork = TRUE)
PROJECT_ROOT <- normalizePath(file.path(AUDIT_ROOT, ".."), winslash = "/", mustWork = TRUE)
DISC_ROOT <- file.path(PROJECT_ROOT, "phase2_250gene_spatial_discovery")
FREEZE_DISCOVERY <- file.path(DISC_ROOT, "freeze")
branch_07e_path <- file.path(DISC_ROOT, "data/processed/branch_07e.rds")
RESID_DIR <- if (file.exists(branch_07e_path)) {
  readRDS(branch_07e_path)$residual_dir
} else {
  file.path(DISC_ROOT, "results/07e_residual/residual_expression_by_patient_exact_dedup")
}

cfg <- yaml::read_yaml(file.path(AUDIT_ROOT, "config", "factor_audit_constants.yml"))
kgrid <- yaml::read_yaml(file.path(AUDIT_ROOT, "config", "frozen_K_grid.yml"))$K_grid

log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste0(...))
  cat(msg, "\n")
  dir.create(file.path(AUDIT_ROOT, "logs"), showWarnings = FALSE, recursive = TRUE)
  cat(msg, "\n", file = file.path(AUDIT_ROOT, "logs", "degeneracy_audit_pipeline.log"), append = TRUE)
}

audit_log_path <- file.path(AUDIT_ROOT, "logs", "discovery_factor_degeneracy_optimalK_audit.tsv")
audit_init <- function() {
  if (!file.exists(audit_log_path)) {
    fwrite(data.table(timestamp = character(), step = character(), action = character(),
                      input = character(), input_sha256 = character(),
                      output = character(), output_sha256 = character(),
                      status = character(), notes = character()),
           audit_log_path, sep = "\t")
  }
}
audit_log <- function(step, action, input = "", input_sha256 = "",
                      output = "", output_sha256 = "", status = "OK", notes = "") {
  fwrite(data.table(timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                    step = step, action = action, input = input, input_sha256 = input_sha256,
                    output = output, output_sha256 = output_sha256, status = status, notes = notes),
         audit_log_path, sep = "\t", append = TRUE)
  log_msg("[audit]", step, "|", action, "|", status)
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256")
sha256_string <- function(x) digest::digest(object = x, algo = "sha256")

effective_rank <- function(lambda) {
  lambda <- lambda[lambda > 0 & is.finite(lambda)]
  if (length(lambda) == 0) return(NA_real_)
  (sum(lambda)^2) / sum(lambda^2)
}

analysis_gene_order <- function() {
  elig_path <- file.path(FREEZE_DISCOVERY, "eligible_genes_200.tsv")
  elig <- fread(elig_path)
  if (!"gene" %in% names(elig) || uniqueN(elig$gene) != nrow(elig)) {
    stop("Invalid frozen eligible-gene order: ", elig_path)
  }
  elig$gene
}

# ---- Load all residual sections (patient/section/spot/gene) ----
load_residuals <- function() {
  files <- list.files(RESID_DIR, full.names = TRUE)
  secs <- lapply(files, readRDS)
  names(secs) <- vapply(secs, function(x) x$section, character(1))
  # Defensive exact-deduplication. Upstream 07E now writes only unique
  # physical sections, but this guard prevents a stale duplicate record from
  # silently re-entering any downstream patient-level estimand.
  idx <- rbindlist(lapply(names(secs), function(section) {
    x <- secs[[section]]
    data.table(
      section = section,
      patient = x$patient,
      residual_sha256 = digest::digest(x$residual, algo = "sha256", serialize = TRUE)
    )
  }))
  setorder(idx, patient, residual_sha256, section)
  idx[, keep := seq_len(.N) == 1L, by = .(patient, residual_sha256)]
  secs[idx[keep == TRUE]$section]
}

# ---- Original 07I factor method (reproduced exactly) ----
# spectral FA: loadings = U * sqrt(L) for first K components; varimax rotation.
run_fa_07I <- function(mat, K, rotate = TRUE) {
  ev <- eigen(mat, symmetric = TRUE)
  U <- ev$vectors[, seq_len(K), drop = FALSE]
  L <- ev$values[seq_len(K)]
  L[L < 0] <- 0
  loadings <- U %*% diag(sqrt(L), K)
  rownames(loadings) <- rownames(mat)
  colnames(loadings) <- paste0("F", seq_len(K))
  if (rotate && K > 1) {
    rot <- varimax(loadings)
    return(rot$loadings)
  }
  loadings
}

# ---- Factor scores: loadings projection (as 07I) ----
score_loading_projection <- function(R, L) {
  g <- intersect(rownames(L), rownames(R))
  Lg <- L[g, , drop = FALSE]
  Rg <- R[g, , drop = FALSE]
  fin <- is.finite(Rg)
  S <- matrix(NA_real_, ncol(L), ncol(R), dimnames = list(colnames(L), colnames(R)))
  for (k in seq_len(ncol(L))) {
    num <- colSums(Rg * Lg[, k], na.rm = TRUE)
    den <- colSums(abs(Lg[, k]) * fin)
    den[den == 0] <- NA_real_
    S[k, ] <- num / den
  }
  S
}

# ---- Mathematically valid factor scores (manual: regression / Bartlett / AR) ----
# For residual matrix R (genes x spots) and loadings L (genes x K) with
# communalities: psi = 1 - rowSums(L^2) (uniquenesses).
# Regression scores:   B = (L' Sigma^-1 L)^-1 L' Sigma^-1, Sigma = LL' + diag(psi)
# Bartlett scores:     B = (L' Psi^-1 L)^-1 L' Psi^-1
# Anderson-Rubin:      orthonormalized Bartlett (correlation-normalized)
score_manual <- function(R, L, method = "Bartlett") {
  g <- intersect(rownames(L), rownames(R))
  if (length(g) < 3) return(NULL)
  Lg <- L[g, , drop = FALSE]
  Rg <- R[g, , drop = FALSE]
  # keep only rows with finite values (complete rows for stability)
  ok_rows <- apply(is.finite(Rg), 1, all)
  if (sum(ok_rows) < 3) {
    # fall back: fill missing with row median
    Rg[!is.finite(Rg)] <- NA
    Rg <- t(apply(Rg, 1, function(x) ifelse(is.finite(x), x, median(x, na.rm = TRUE))))
  }
  K <- ncol(Lg)
  Psi <- diag(pmax(1 - rowSums(Lg^2), 1e-6), length(g))
  if (method == "Bartlett") {
    M <- solve(t(Lg) %*% MASS::ginv(Psi) %*% Lg)
    B <- M %*% t(Lg) %*% MASS::ginv(Psi)
  } else if (method == "regression") {
    Sigma <- Lg %*% t(Lg) + Psi
    Sigma_inv <- MASS::ginv(Sigma)
    # Orthogonal-factor regression (Thurstone) coefficients: L' Sigma^-1.
    B <- t(Lg) %*% Sigma_inv
  } else if (method == "Anderson-Rubin") {
    # Start from Bartlett coefficients and whiten their model-implied score
    # covariance, yielding mutually orthogonal unit-variance scores.
    Sigma <- Lg %*% t(Lg) + Psi
    Psi_inv <- MASS::ginv(Psi)
    B0 <- solve(t(Lg) %*% Psi_inv %*% Lg) %*% t(Lg) %*% Psi_inv
    score_cov <- B0 %*% Sigma %*% t(B0)
    e <- eigen(score_cov, symmetric = TRUE)
    cov_half_inv <- e$vectors %*% diag(1 / sqrt(pmax(e$values, 1e-8)), K) %*% t(e$vectors)
    B <- cov_half_inv %*% B0
  } else {
    return(NULL)
  }
  # scores = B %*% R (factors x spots)
  S <- B %*% Rg
  rownames(S) <- colnames(L)
  S
}

score_psych <- function(R, L, method = "Bartlett") {
  score_manual(R, L, method)
}

# ---- Meta correlation matrix from patient correlation matrices ----
meta_cor_from_patient_matrices <- function(patient_mats, gene_order) {
  n <- length(gene_order)
  acc <- matrix(0, n, n, dimnames = list(gene_order, gene_order))
  cnt <- matrix(0, n, n, dimnames = list(gene_order, gene_order))
  for (pm in patient_mats) {
    z <- 0.5 * log((1 + pmax(pmin(pm, 0.999999), -0.999999)) / (1 - pmax(pmin(pm, 0.999999), -0.999999)))
    ok <- is.finite(z)
    acc[ok] <- acc[ok] + z[ok]
    cnt[ok] <- cnt[ok] + 1
  }
  tanh(acc / pmax(cnt, 1))
}

# ---- Patient residual correlation matrix (Spearman via ranks) ----
patient_residual_cor <- function(resid_sections, patient, gene_order) {
  secs_p <- resid_sections[vapply(resid_sections, function(x) x$patient == patient, logical(1))]
  if (length(secs_p) == 0) return(NULL)
  n <- length(gene_order)
  zacc <- matrix(0, n, n, dimnames = list(gene_order, gene_order))
  zcnt <- matrix(0, n, n, dimnames = list(gene_order, gene_order))
  for (r in secs_p) {
    Rm <- r$residual
    g <- rownames(Rm)
    if (length(g) < 5) next
    mr <- t(apply(Rm, 1, rank, na.last = "keep", ties.method = "average"))
    cm <- cor(t(mr), use = "pairwise.complete.obs")
    z <- 0.5 * log((1 + pmax(pmin(cm, 0.999999), -0.999999)) / (1 - pmax(pmin(cm, 0.999999), -0.999999)))
    ok <- is.finite(z)
    z_sub <- zacc[g, g]; c_sub <- zcnt[g, g]
    z_sub[ok] <- z_sub[ok] + z[ok]
    c_sub[ok] <- c_sub[ok] + 1
    zacc[g, g] <- z_sub
    zcnt[g, g] <- c_sub
  }
  tanh(zacc / pmax(zcnt, 1))
}

# ---- Moran helpers ----
build_knn_graph <- function(coords_xy, k = 6L) {
  n <- nrow(coords_xy)
  if (n < k + 1) return(NULL)
  nn <- FNN::get.knn(coords_xy, k = min(k, n - 1))
  idx <- nn$nn.index
  i <- rep(seq_len(n), each = ncol(idx))
  j <- as.vector(t(idx))
  keep <- i != j
  A <- sparseMatrix(i = i[keep], j = j[keep], x = rep(1, sum(keep)), dims = c(n, n))
  rs <- Matrix::rowSums(A); rs[rs == 0] <- 1
  A / rs
}
morans_I <- function(z, A) {
  n <- length(z)
  zc <- z - mean(z)
  s2 <- sum(zc^2)
  if (s2 == 0 || !is.finite(s2)) return(NA_real_)
  (n / sum(A)) * sum(zc * as.vector(A %*% zc)) / s2
}
