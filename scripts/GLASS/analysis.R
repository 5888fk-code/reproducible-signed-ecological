args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript analysis.R <new run directory>")
output <- args[[1L]]
if (!dir.exists(output) || length(list.files(output)) > 0L) {
  stop("The run directory must exist and be empty.")
}
RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
options(digits = 17)

inputs <- c(
  utilities = "inputs/longitudinal_utils.R",
  geometry_script = "inputs/geometry_constraint_test.R",
  seeds = "inputs/random_seeds.yml",
  direction = "inputs/frozen_transition_direction.tsv",
  weights = "inputs/consensus_coupling_matrix.tsv",
  manifest = "inputs/GLASS_eligible_pairs.tsv",
  glass_changes = "inputs/C_patient_transition_vectors.tsv",
  gse_changes = "inputs/B_patient_transition_vectors.tsv",
  glass_frozen = "inputs/GLASS_all_patient_changes.tsv",
  gse_frozen = "inputs/GSE339484_all_patient_changes.tsv",
  weights_frozen = "inputs/figure_consensus_coupling_matrix.tsv",
  archived_metrics = "inputs/original_named_patient_K_Q.tsv",
  archived_geometry = "inputs/signed_laplacian_results.tsv",
  archived_geometry_null = "inputs/signed_laplacian_null_distributions.tsv",
  archived_direction = "inputs/C_validation_results.tsv"
)
stopifnot(all(file.exists(inputs)))
read_input <- function(key) {
  read.delim(inputs[[key]], check.names = FALSE, stringsAsFactors = FALSE, na.strings = "")
}
write_table <- function(x, name) {
  write.table(x, file.path(output, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_table(data.frame(input = names(inputs), path = unname(inputs)), "input_paths.tsv")

# Import only the numerical functions from the historical utility file.
# Sourcing the entire file would initialize historical paths and dependencies.
utils <- new.env()
functions <- c(
  "mech_names", "q_null", "p_emp_ge", "p_emp_le", "concentration",
  "unit_rows", "signflip_null", "alignment_signflip_null", "cos_sim",
  "signed_laplacian_Q", "edge_compatibility"
)
loaded <- character()
for (expr in parse(inputs[["utilities"]], encoding = "UTF-8")) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-"))) {
    name <- as.character(expr[[2L]])
    if (length(name) == 1L && name %in% functions) {
      eval(expr, envir = utils)
      loaded <- c(loaded, name)
    }
  }
}
stopifnot(setequal(loaded, functions))
get_seed <- function(name) {
  lines <- grep(paste0("^", name, ": [0-9]+$"), readLines(inputs[["seeds"]]), value = TRUE)
  stopifnot(length(lines) == 1L)
  as.integer(sub("^.+: ", "", lines))
}
utils$seeds <- list(glass_validation = get_seed("glass_validation"))
geometry_seed <- get_seed("geometry_label_perm")
B_geometry <- 10000L
B_direction <- 100000L

programs <- utils$mech_names
read_weights <- function(key) {
  tab <- read_input(key)
  W <- as.matrix(tab[, programs])
  rownames(W) <- tab$mechanism_i
  W[programs, programs]
}
W <- read_weights("weights")
stopifnot(identical(W, read_weights("weights_frozen")), max(abs(W - t(W))) < 1e-12)
read_changes <- function(key) {
  tab <- read_input(key)
  D <- as.matrix(tab[, programs])
  rownames(D) <- tab$patient_id
  stopifnot(
    !anyNA(rownames(D)), !anyDuplicated(rownames(D)),
    all(is.finite(D)), all(rowSums(D^2) > 1e-12)
  )
  D
}
gse <- read_changes("gse_changes")
glass <- read_changes("glass_changes")
gse_frozen <- read_changes("gse_frozen")
glass_frozen <- read_changes("glass_frozen")
stopifnot(
  setequal(rownames(gse), rownames(gse_frozen)),
  setequal(rownames(glass), rownames(glass_frozen)),
  identical(gse, gse_frozen[rownames(gse), , drop = FALSE]),
  identical(glass, glass_frozen[rownames(glass), , drop = FALSE])
)

# Assign subsets from original pathology only, before consulting K, Q, or R.
manifest <- read_input("manifest")
stopifnot(
  nrow(manifest) == 115L, nrow(glass) == 115L, nrow(gse) == 10L,
  !anyNA(manifest$patient_id), !anyDuplicated(manifest$patient_id),
  setequal(manifest$patient_id, rownames(glass)),
  all(manifest$idh_status == "IDHwt"),
  all(grepl("-TP-", manifest$aliquot_pri, fixed = TRUE)),
  all(grepl("-R1-", manifest$aliquot_rec, fixed = TRUE)),
  length(unique(c(manifest$aliquot_pri, manifest$aliquot_rec))) == 230L
)
manifest <- manifest[match(rownames(glass), manifest$patient_id), ]
only_gbm <- manifest$grade == "IV" & manifest$histology == "Glioblastoma"
grade_iv <- manifest$grade == "IV"
stopifnot(sum(only_gbm) == 106L, sum(grade_iv) == 107L, sum(grade_iv & !only_gbm) == 1L)
subsets <- list(
  GLASS = seq_len(nrow(glass)),
  GLASS_GBM_IV = which(only_gbm),
  GLASS_grade_IV = which(grade_iv)
)
selection <- aggregate(
  list(pair_count = rep.int(1L, nrow(manifest))),
  list(primary_histology = manifest$histology, primary_grade = manifest$grade,
       IDH_status = manifest$idh_status,
       included_GBM_IV = only_gbm, included_grade_IV = grade_iv), sum
)
write_table(selection, "selection_flow.tsv")

patient_statistics <- function(D) {
  cbind(
    Q = apply(D, 1L, function(x) utils$signed_laplacian_Q(W, x)),
    K = apply(D, 1L, function(x) utils$edge_compatibility(W, x))
  )
}
observed <- list(GSE339484 = patient_statistics(gse), GLASS = patient_statistics(glass))
archived_metrics <- read_input("archived_metrics")
for (cohort in names(observed)) {
  a <- archived_metrics[archived_metrics$cohort == cohort, ]
  m <- observed[[cohort]]
  stopifnot(!anyDuplicated(a$patient_id), setequal(a$patient_id, rownames(m)))
  a <- a[match(rownames(m), a$patient_id), ]
  stopifnot(max(abs(a$Q_observed - m[, "Q"]), abs(a$K_observed - m[, "K"])) < 1e-12)
}

# Cache all 720 possible label permutations per patient. The original RNG
# sequence is then replayed in the original cohort, replicate and patient order.
n_programs <- ncol(W)
permutations <- as.matrix(expand.grid(rep(list(seq_len(n_programs)), n_programs)))
permutations <- permutations[apply(permutations, 1L, anyDuplicated) == 0L, , drop = FALSE]
stopifnot(nrow(permutations) == factorial(n_programs))
place_value <- n_programs^(seq_len(n_programs) - 1L)
codes <- as.integer((permutations - 1L) %*% place_value) + 1L
permutation_index <- integer(n_programs^n_programs)
permutation_index[codes] <- seq_len(nrow(permutations))
cache_statistics <- function(D) {
  lapply(seq_len(nrow(D)), function(i) {
    delta <- as.numeric(D[i, ])
    shifted <- matrix(delta[permutations], nrow = nrow(permutations), dimnames = list(NULL, programs))
    patient_statistics(shifted)
  })
}
replay <- function(D, selection) {
  cache <- cache_statistics(D)
  replicates <- matrix(NA_real_, B_geometry, 2L * length(selection))
  for (b in seq_len(B_geometry)) {
    metrics <- vapply(cache, function(tab) {
      code <- 1L + sum((sample.int(n_programs) - 1L) * place_value)
      tab[permutation_index[code], ]
    }, numeric(2L))
    replicates[b, ] <- unlist(lapply(selection, function(idx) {
      c(median(metrics[1L, idx]), median(metrics[2L, idx]))
    }), use.names = FALSE)
  }
  do.call(rbind, lapply(seq_along(selection), function(i) {
    data.frame(cohort = names(selection)[i], replicate = seq_len(B_geometry),
               Q_null = replicates[, 2L * i - 1L], K_null = replicates[, 2L * i])
  }))
}
set.seed(geometry_seed)
gse_null <- replay(gse, list(GSE339484 = seq_len(nrow(gse))))
glass_null <- replay(glass, subsets)
geometry_null <- rbind(gse_null, glass_null)

archived_null <- read_input("archived_geometry_null")
original <- geometry_null[geometry_null$cohort %in% c("GSE339484", "GLASS"), ]
stopifnot(identical(original$cohort, archived_null$cohort), identical(original$replicate, archived_null$replicate))
replay_error <- max(abs(original$Q_null - archived_null$Q_null), abs(original$K_null - archived_null$K_null))
stopifnot(replay_error < 1e-12)
for (cohort in setdiff(names(subsets), "GLASS")) {
  observed[[cohort]] <- observed$GLASS[subsets[[cohort]], , drop = FALSE]
}
geometry_summary <- do.call(rbind, lapply(names(observed), function(cohort) {
  m <- observed[[cohort]]
  null <- geometry_null[geometry_null$cohort == cohort, ]
  Q <- median(m[, "Q"])
  K <- median(m[, "K"])
  data.frame(
    cohort = cohort, n_patients = nrow(m), n_K_positive = sum(m[, "K"] > 0),
    frac_K_positive = mean(m[, "K"] > 0), Q_observed_median = Q, K_observed_median = K,
    Q_null_median = median(null$Q_null), Q_null_q05 = utils$q_null(null$Q_null, 0.05),
    Q_null_q95 = utils$q_null(null$Q_null, 0.95), Q_lower_tail_count = sum(null$Q_null <= Q),
    P_Q_lower = utils$p_emp_le(Q, null$Q_null),
    K_null_median = median(null$K_null), K_null_q95 = utils$q_null(null$K_null, 0.95),
    K_upper_tail_count = sum(null$K_null >= K), P_K_upper = utils$p_emp_ge(K, null$K_null)
  )
}))
reference_geometry <- read_input("archived_geometry")
base_geometry <- geometry_summary[match(reference_geometry$cohort, geometry_summary$cohort), ]
for (key in setdiff(names(reference_geometry), "cohort")) {
  stopifnot(max(abs(base_geometry[[key]] - reference_geometry[[key]])) < 1e-12)
}
write_table(geometry_summary, "geometry_summary.tsv")
write_table(geometry_null, "geometry_null_draws.tsv")

reference_direction <- read_input("direction")
t_star <- setNames(reference_direction$t_star, reference_direction$mechanism)[programs]
stopifnot(all(is.finite(t_star)), abs(sum(t_star^2) - 1) < 1e-12)
direction_results <- lapply(names(subsets), function(cohort) {
  D <- glass[subsets[[cohort]], , drop = FALSE]
  concentration <- utils$concentration(D)
  R_test <- utils$signflip_null(D, B_mc = B_direction, seed_key = "glass_validation")
  alignment_test <- utils$alignment_signflip_null(D, t_star, B_mc = B_direction, seed_key = "glass_validation")
  patient_cosine <- apply(D, 1L, function(x) utils$cos_sim(x, t_star))
  list(
    summary = data.frame(
      cohort = cohort, n_patients = nrow(D), R = concentration$R,
      R_null_q95 = utils$q_null(R_test$R_null, 0.95), R_null_q99 = utils$q_null(R_test$R_null, 0.99),
      R_P = R_test$P, cosine_to_frozen_discovery = alignment_test$observed,
      cosine_P = alignment_test$P,
      median_patient_cosine = median(patient_cosine),
      frac_patient_cosines_positive = mean(patient_cosine > 0), signflip_draws = R_test$B
    ),
    draws = data.frame(cohort = cohort, replicate = seq_len(R_test$B),
                       R_null = R_test$R_null, cosine_null = alignment_test$alignment_null)
  )
})
direction_summary <- do.call(rbind, lapply(direction_results, `[[`, "summary"))
reference_R <- read_input("archived_direction")
stopifnot(
  abs(direction_summary$R[1L] - reference_R$R) < 1e-12,
  abs(direction_summary$R_P[1L] - reference_R$concentration_signflip_P) < 1e-12,
  abs(direction_summary$cosine_to_frozen_discovery[1L] - reference_R$cohort_alignment) < 1e-12,
  abs(direction_summary$cosine_P[1L] - reference_R$alignment_signflip_P) < 1e-12
)
write_table(direction_summary, "direction_summary.tsv")
write_table(do.call(rbind, lapply(direction_results, `[[`, "draws")), "direction_null_draws.tsv")
writeLines(c(
  paste("Geometry seed", geometry_seed), paste("Geometry draws per subset", B_geometry),
  paste("Direction seed", utils$seeds$glass_validation), paste("Direction draws per subset", B_direction),
  paste("RNG", paste(RNGkind(), collapse = ", ")),
  paste("Original two cohorts reproduced against", nrow(original), "archived geometry draws"),
  paste("Maximum absolute difference from archived geometry draws", format(replay_error, digits = 16)),
  "All archived GSE339484 and GLASS patient K/Q values reproduced within 1e-12.",
  "Full-cohort GLASS R and descriptive cosine and both P values reproduced within 1e-12.",
  "Selection occurred using historical primary pathology labels and preserved original calibrations.",
  capture.output(sessionInfo())
), file.path(output, "verification.txt"))
print(geometry_summary, row.names = FALSE)
print(direction_summary, row.names = FALSE)
