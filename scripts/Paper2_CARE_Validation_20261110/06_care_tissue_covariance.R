if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
}
root <- "Paper2_CARE_Validation_20261110"
out <- file.path(root, "results/care_tissue_covariance")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(data, name) {
  write.table(data, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
programs <- c("VASCULAR", "HYPOXIA", "IMMUNE", "ECM", "NEURAL", "REACTIVE")
frozen <- "GBM_Paper2_BiologicalDirections_Trajectory_MRI"
w_table <- read.delim(file.path(frozen, "07_discovery_coupling_geometry/consensus_coupling_matrix.tsv"),
                      check.names = FALSE)
W <- as.matrix(w_table[, -1L])
rownames(W) <- w_table[[1L]]
W <- W[programs, programs]
stopifnot(isSymmetric(unname(W), tol = 1e-12), all(is.finite(W)))
edge <- which(upper.tri(W), arr.ind = TRUE)
weight <- W[edge]
denominator <- sum(abs(weight))
permutations <- function(v) {
  if (length(v) == 1L) return(matrix(v, nrow = 1L))
  do.call(rbind, lapply(v, function(first) {
    cbind(first, permutations(v[v != first]))
  }))
}
labels <- permutations(seq_len(6L))
stopifnot(nrow(labels) == 720L, !anyDuplicated(as.data.frame(labels)))
label_weights <- t(apply(labels, 1L, function(p) W[p, p][edge]))

center <- function(d, blocks) {
  result <- d
  for (idx in blocks) result[idx, ] <- sweep(d[idx, , drop = FALSE], 2L,
                                             colMeans(d[idx, , drop = FALSE]), "-")
  result
}
statistic <- function(d, blocks) {
  residual <- center(d, blocks)
  C <- crossprod(residual) / (nrow(d) - length(blocks))
  sum(weight * C[edge]) / denominator
}

run <- function(cohort, mode) {
  input <- file.path(root, "results/raw_bridge_first_recurrence", cohort, "patient_deltas.tsv")
  data <- read.delim(input, check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(data$patient_id), all(is.finite(as.matrix(data[, programs]))))
  group_n <- table(data$center)
  excluded <- data[!data$center %in% names(group_n)[group_n >= 2L], ]
  data <- data[data$center %in% names(group_n)[group_n >= 2L], ]
  d <- as.matrix(data[, programs])
  if (mode == "unit_patient_vector") {
    norm <- sqrt(rowSums(d^2))
    stopifnot(all(norm > 0))
    d <- d / norm
  }
  blocks <- split(seq_len(nrow(data)), data$center)
  residual <- center(d, blocks)
  C <- crossprod(residual) / (nrow(d) - length(blocks))
  observed <- statistic(d, blocks)
  set.seed(20261110)
  null <- replicate(10000L, {
    shuffled <- d
    for (idx in blocks) {
      for (j in seq_len(ncol(d))) shuffled[idx, j] <- d[sample(idx), j]
    }
    statistic(shuffled, blocks)
  })
  set.seed(20261110)
  boot <- replicate(5000L, {
    indices <- unlist(lapply(blocks, function(idx) sample(idx, length(idx), replace = TRUE)), use.names = FALSE)
    boot_blocks <- split(seq_along(indices), data$center[indices])
    statistic(d[indices, , drop = FALSE], boot_blocks)
  })
  ci <- quantile(boot, c(.025, .975), names = FALSE)
  relabeled <- drop(label_weights %*% C[edge]) / denominator
  # Floating-point ties are counted together in the exhaustive label reference.
  tolerance <- 1e-12 * max(1, abs(observed))
  exact_p <- mean(relabeled >= observed - tolerance)
  summaries <- data.frame(cohort, mode, patients = nrow(data), centers = length(blocks),
                          excluded_singleton_patients = nrow(excluded), T = observed,
                          bootstrap_low = ci[1L], bootstrap_high = ci[2L],
                          null_mean = mean(null), null_median = median(null),
                          patient_permutation_p = (1 + sum(null >= observed)) / (length(null) + 1),
                          null_draws = length(null), bootstrap_draws = length(boot),
                          label_reference_p = exact_p,
                          label_reference_percentile_strict = mean(relabeled < observed - tolerance),
                          labels_at_least_observed = sum(relabeled >= observed - tolerance))
  loo <- do.call(rbind, lapply(names(blocks), function(site) {
    take <- data$center != site
    data.frame(cohort, mode, omitted_center = site, patients = sum(take),
                T = statistic(d[take, , drop = FALSE], split(seq_len(sum(take)), data$center[take])))
  }))
  by_center <- do.call(rbind, lapply(names(blocks), function(site) {
    idx <- blocks[[site]]
    data.frame(cohort, mode, center = site, patients = length(idx),
                T = statistic(d[idx, , drop = FALSE], list(seq_along(idx))))
  }))
  second_raw <- crossprod(d) / nrow(d)
  second_within <- crossprod(residual) / nrow(d)
  means_matrix <- d - residual
  second_mean <- crossprod(means_matrix) / nrow(d)
  identity_error <- max(abs(second_raw - second_within - second_mean))
  stopifnot(identity_error < 1e-10, abs(observed - sum(weight * C[edge]) / denominator) < 1e-12)
  second <- data.frame(cohort, mode,
                        part = c("raw_second_moment", "center_mean_component", "within_center_component"),
                        weighted_off_diagonal = vapply(list(second_raw, second_mean, second_within),
                          function(m) sum(weight * m[edge]) / denominator, numeric(1L)),
                        max_matrix_decomposition_error = identity_error)
  edges <- data.frame(cohort, mode, program_a = programs[edge[, 1L]], program_b = programs[edge[, 2L]],
                       W = weight, within_center_covariance = C[edge], contribution_T = weight * C[edge] / denominator)
  prefix <- paste(cohort, mode, sep = "_")
  write_tsv(data.frame(patient_id = data$patient_id, center = data$center, residual),
             paste0(prefix, "_centered_deltas.tsv"))
  write_tsv(data.frame(draw = seq_along(null), T = null), paste0(prefix, "_patient_null.tsv"))
  write_tsv(data.frame(draw = seq_along(boot), T = boot), paste0(prefix, "_bootstrap.tsv"))
  write_tsv(data.frame(labels, T = relabeled), paste0(prefix, "_network_label_reference.tsv"))
  print(summaries, row.names = FALSE)
  list(summary = summaries, leave_one_center_out = loo, per_center = by_center,
       second_moment = second, edge_contributions = edges)
}

fits <- list()
for (cohort in c("no_known_GLASS_overlap", "all_first_recurrences")) {
  for (mode in c("original_score", "unit_patient_vector")) {
    fits[[paste(cohort, mode)]] <- run(cohort, mode)
  }
}
for (name in names(fits[[1L]])) {
  write_tsv(do.call(rbind, lapply(fits, `[[`, name)), paste0(name, ".tsv"))
}
writeLines(capture.output(sessionInfo()), file.path(out, "R_SESSION_INFO.txt"))
