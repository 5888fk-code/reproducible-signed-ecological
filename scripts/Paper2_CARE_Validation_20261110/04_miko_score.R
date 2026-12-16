if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
}
project <- "Paper2_CARE_Validation_20261110"
root <- file.path(project, "results/miko_pilot")
args <- commandArgs(trailingOnly = TRUE)
cohort <- if (length(args)) args[1L] else "concordant_specimens"
stopifnot(cohort %in% c("concordant_specimens", "release_label_sensitivity"))
out <- file.path(root, cohort)
dir.create(out, showWarnings = FALSE)
frozen <- "GBM_Paper2_BiologicalDirections_Trajectory_MRI"
write_tsv <- function(data, name) {
  write.table(data, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
x <- readRDS(file.path(root, "linear_profiles.rds"))
pairs <- x$pairs[x$pairs$passes_pilot_lineage_gate, ]
identity <- read.delim(file.path(project, "inputs/miko_specimen_identity_audit.tsv"))
source_map <- read.delim(paste0("../input_resources/lineage_validation/",
                              "metadata/MIKO_SAMPLE_PATIENT_MAP.tsv"))
stopifnot(identical(identity$release_source_barcode,
                    source_map$barcode[match(identity$release_sample, source_map$sample)]))
if (cohort == "concordant_specimens") {
  resolved <- identity$release_sample[identity$cross_source_id_status == "consistent"]
  pairs <- pairs[pairs$primary %in% resolved & pairs$recurrence %in% resolved, ]
}
cores <- x$cores
ids <- pairs$patient_id
n <- nrow(pairs)
stopifnot(n == if (cohort == "concordant_specimens") 3L else 4L, length(cores) == 3L)
write_tsv(pairs, "scored_pairs.tsv")
A <- readRDS(file.path(frozen, "02_freeze/anchored_mechanism_directions.rds"))[["8"]]
order <- c("VASCULAR", "HYPOXIA", "IMMUNE", "ECM", "NEURAL", "REACTIVE")
W_table <- read.delim(file.path(frozen, "07_discovery_coupling_geometry/consensus_coupling_matrix.tsv"),
                      check.names = FALSE)
W <- as.matrix(W_table[, -1])
rownames(W) <- W_table[[1L]]
W <- W[order, order]
stopifnot(identical(colnames(A), order), isSymmetric(unname(W), tol = 1e-12))
L <- diag(colSums(abs(W))) - W
edge <- which(upper.tri(W), arr.ind = TRUE)
w <- W[edge]
denom <- sum(abs(w))
genes <- names(x$profiles[[pairs$primary[1L]]]$all$mean_cpm)
stopifnot(length(genes) > 0, all(genes %in% rownames(A)))

get_profile <- function(s, mode) {
  p <- x$profiles[[s]][cores]
  if (mode == "equal_nucleus") {
    weights <- vapply(p, `[[`, numeric(1L), "n")
    expression <- vapply(p, `[[`, setNames(numeric(length(genes)), genes), "mean_cpm")
  } else {
    weights <- vapply(p, `[[`, numeric(1L), "umi")
    expression <- vapply(p, function(z) z$sum_umi / z$umi * 1e6, numeric(length(genes)))
  }
  list(weights = weights / sum(weights), expression = expression)
}

make_calibration <- function(m00, mode) {
  log_cpm <- log2(m00 + 1)
  center <- apply(log_cpm, 1L, median)
  scale0 <- apply(log_cpm, 1L, mad)
  fallback <- !is.finite(scale0) | scale0 == 0
  scale0[fallback] <- apply(log_cpm[fallback, , drop = FALSE], 1L, sd)
  usable <- is.finite(scale0) & scale0 > 0
  scale <- 1.4826 * scale0
  a <- A[genes[usable], , drop = FALSE]
  coverage <- colSums(abs(a)) / colSums(abs(A))
  audit <- data.frame(mode, program = order, frozen_features = nrow(A), measured_features = length(genes),
                      measured_l1 = unname(colSums(abs(A[genes, , drop = FALSE])) / colSums(abs(A))),
                      effective_features = sum(usable), effective_l1 = unname(coverage),
                      passes_0.80 = unname(coverage >= .80))
  write_tsv(audit, paste0(mode, "_gene_weight_coverage.tsv"))
  write_tsv(data.frame(mode, gene = genes, primary_median = center, scale, usable,
                       n_zeros_in_calibration = rowSums(m00 == 0)), paste0(mode, "_calibration.tsv"))
  stopifnot(all(coverage >= .80))
  function(m) {
    z <- sweep(sweep(log2(m[usable, , drop = FALSE] + 1), 1L, center[usable], "-"),
               1L, scale[usable], "/")
    t(sweep(crossprod(a, z), 1L, colSums(abs(a)), "/"))
  }
}

get_T <- function(m) {
  c <- cov(m)
  sum(w * c[edge]) / denom
}
summarize_changes <- function(deltas, mode) {
  patient <- do.call(rbind, lapply(names(deltas), function(arm) {
    d <- deltas[[arm]]
    colnames(d) <- order
    norms <- rowSums(d^2)
    q <- rowSums((d %*% L) * d) / norms
    k <- drop(sign(d[, edge[, 1L]] * d[, edge[, 2L]]) %*% w) / denom
    data.frame(mode, patient_id = ids, arm, d, norm = sqrt(norms), Q = q, K = k)
  }))
  stats <- do.call(rbind, lapply(names(deltas), function(arm) {
    d <- deltas[[arm]]
    p <- patient[patient$arm == arm, ]
    data.frame(mode, arm, pairs = n, T = get_T(d), median_norm = median(p$norm),
               median_Q = median(p$Q), median_K = median(p$K), K_positive = sum(p$K > 0))
  }))
  edges <- do.call(rbind, lapply(names(deltas), function(arm) {
    v <- cov(deltas[[arm]])[edge]
    data.frame(mode, arm, program_a = order[edge[, 1L]], program_b = order[edge[, 2L]],
               weight = w, covariance = v, weighted_contribution = w * v / denom)
  }))
  loo <- do.call(rbind, lapply(names(deltas), function(arm) {
    d <- deltas[[arm]]
    data.frame(mode, arm, excluded_patient = ids, T = vapply(seq_len(n), function(i) {
      get_T(d[-i, , drop = FALSE])
    }, numeric(1L)))
  }))
  list(patient = patient, stats = stats, edges = edges, loo = loo)
}

run <- function(mode) {
  a <- lapply(pairs$primary, get_profile, mode = mode)
  b <- lapply(pairs$recurrence, get_profile, mode = mode)
  matrix_by_pair <- function(f) vapply(seq_len(n), f, numeric(length(genes)))
  mix <- function(x, p) drop(x$expression %*% p$weights)
  m00 <- matrix_by_pair(function(i) mix(a[[i]], a[[i]]))
  m10 <- matrix_by_pair(function(i) mix(a[[i]], b[[i]]))
  m01 <- matrix_by_pair(function(i) mix(b[[i]], a[[i]]))
  m11 <- matrix_by_pair(function(i) mix(b[[i]], b[[i]]))
  score <- make_calibration(m00, mode)
  mixtures <- lapply(list(M00 = m00, M10 = m10, M01 = m01, M11 = m11), score)
  with(mixtures, {
    total <- M11 - M00
    expression <- ((M01 - M00) + (M11 - M10)) / 2
    composition <- ((M10 - M00) + (M11 - M01)) / 2
    identity_error <- max(abs(total - expression - composition))
    stopifnot(identity_error <= 1e-10)
    all_counts <- function(s) {
      v <- x$profiles[[s]]$all
      v$sum_umi / v$umi * 1e6
    }
    all_nuclei <- score(vapply(pairs$recurrence, all_counts, numeric(length(genes)))) -
      score(vapply(pairs$primary, all_counts, numeric(length(genes))))
    deltas <- list(all_nuclei = all_nuclei, total = total, expression = expression,
                   composition = composition)
    if (mode == "equal_nucleus") {
      fixed <- list(weights = rowMeans(vapply(a, `[[`, numeric(length(cores)), "weights")))
      write_tsv(data.frame(lineage = cores, fixed_cohort_weight = fixed$weights), "fixed_weights.tsv")
      deltas$fixed_cohort_composition <- score(matrix_by_pair(function(i) mix(b[[i]], fixed))) -
        score(matrix_by_pair(function(i) mix(a[[i]], fixed)))
    }
    # UMI mixtures also reconstruct pooled core counts independently of the four-arm calculation.
    pooled_error <- NA_real_
    if (mode == "umi_weighted") {
      pooled <- function(s) {
        v <- x$profiles[[s]][cores]
        Reduce(`+`, lapply(v, `[[`, "sum_umi")) / sum(vapply(v, `[[`, numeric(1L), "umi")) * 1e6
      }
      pooled_error <- max(abs(m00 - vapply(pairs$primary, pooled, numeric(length(genes)))),
                          abs(m11 - vapply(pairs$recurrence, pooled, numeric(length(genes)))))
      stopifnot(pooled_error <= 1e-9)
    }
    measures <- summarize_changes(deltas, mode)
    measures$mixtures <- do.call(rbind, lapply(names(mixtures), function(label) {
      data.frame(mode, patient_id = ids, mixture = label, mixtures[[label]])
    }))
    measures$weights <- rbind(data.frame(mode, patient_id = ids, stage = "primary",
                                         do.call(rbind, lapply(a, `[[`, "weights"))),
                              data.frame(mode, patient_id = ids, stage = "recurrence",
                                         do.call(rbind, lapply(b, `[[`, "weights"))))
    measures$qc <- data.frame(mode, max_score_decomposition_error = identity_error,
                              max_pooled_core_CPM_error = pooled_error)
    measures
  })
}

fits <- lapply(c("equal_nucleus", "umi_weighted"), run)
files <- c(patient = "patient_deltas.tsv", stats = "descriptive_network_summary.tsv",
           edges = "edge_contributions.tsv", loo = "leave_one_patient_out.tsv",
           mixtures = "mixture_scores.tsv", weights = "mixture_weights.tsv", qc = "decomposition_checks.tsv")
for (key in names(files)) {
  write_tsv(do.call(rbind, lapply(fits, `[[`, key)), files[[key]])
}
print(do.call(rbind, lapply(fits, `[[`, "stats")), row.names = FALSE)
