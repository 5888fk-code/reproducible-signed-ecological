# 00_shared.R - Paper 2 shared utilities
# Replicates paper1 frozen conventions (section_z, F0 score, kNN Moran, etc.).
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(yaml)
  library(jsonlite)
  library(digest)
  library(FNN)
  library(parallel)
})

ROOT <- normalizePath(".", winslash = "/", mustWork = TRUE)
cfg <- yaml::read_yaml(file.path(ROOT, "00_config", "paper2_constants.yml"))
seeds <- yaml::read_yaml(file.path(ROOT, "00_config", "random_seeds.yml"))

log_msg <- function(...) {
  msg <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", paste0(...))
  cat(msg, "\n")
  dir.create(file.path(ROOT, "logs"), showWarnings = FALSE, recursive = TRUE)
  cat(msg, "\n", file = file.path(ROOT, "logs", "paper2_pipeline.log"), append = TRUE)
}

sha256_file <- function(path) digest::digest(file = path, algo = "sha256")
sha256_string <- function(x) digest::digest(object = x, algo = "sha256")

# ---- spatial graph (paper1 convention) ----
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
geary_C <- function(z, A) {
  n <- length(z)
  zc <- z - mean(z)
  s2 <- sum(zc^2)
  if (s2 == 0 || !is.finite(s2)) return(NA_real_)
  wsum <- sum(A)
  pair_sum <- 0
  # A is row-normalized directed kNN; use symmetric sum of squared differences
  zi <- rep(z, times = n)
  zj <- rep(z, each = n)
  d <- (zi - zj)^2
  S <- as.vector(A)
  num <- sum(S * d)
  ((n - 1) / (2 * wsum)) * num / s2
}

# ---- within-section z (paper1 convention) ----
section_z <- function(mat) {
  z <- t(scale(t(as.matrix(mat))))
  z[!is.finite(z)] <- 0
  z
}

# ---- F0 score ----
f0_score <- function(z, v) {
  g <- intersect(names(v), rownames(z))
  as.vector(v[g] %*% z[g, , drop = FALSE]) / sum(abs(v[g]))
}

# ---- residualize section z against F0 (paper1 OLS formula) ----
residualize_section <- function(z, F0) {
  g <- rownames(z)
  res_mat <- matrix(NA_real_, length(g), ncol(z), dimnames = list(g, colnames(z)))
  F0c <- F0 - mean(F0, na.rm = TRUE)
  Fss <- sum(F0c^2, na.rm = TRUE)
  if (is.finite(Fss) && Fss > 0) {
    for (gi in seq_along(g)) {
      y <- z[g[gi], ]
      yc <- y - mean(y, na.rm = TRUE)
      beta <- sum(yc * F0c, na.rm = TRUE) / Fss
      res_mat[gi, ] <- yc - beta * F0c
    }
  }
  res_mat[!is.finite(res_mat)] <- 0
  res_mat
}

# ---- soft threshold helpers ----
p_emp <- function(obs, null) (1 + sum(null >= obs, na.rm = TRUE)) / (length(null) + 1)
q_null <- function(null, q) as.numeric(quantile(null, q, na.rm = TRUE, names = FALSE))

# ---- deterministic seed helper ----
set_seed <- function(key) set.seed(as.numeric(seeds[[key]]) %% .Machine$integer.max)
