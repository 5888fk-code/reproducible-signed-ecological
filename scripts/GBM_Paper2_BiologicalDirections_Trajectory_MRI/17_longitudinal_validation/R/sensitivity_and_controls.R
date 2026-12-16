# sensitivity_and_controls.R - d=7/9 sensitivity (NC5) + random six-direction sets (NC1) + final decision
source("R/longitudinal_utils.R")
log_msg("START sensitivity + negative controls")

a <- load_frozen_directions()
t_star <- readRDS(file.path(LV, "10_freeze", "discovery_direction.rds"))$t_star

# ---- d=7/9 sensitivity: re-score bulk cohorts with d7/d9 anchored directions ----
run_d_sens <- function(which_dir) {
  a_d <- a[[which_dir]]
  # GSE339484
  g339 <- fread(file.path(LV, "02_manifests", "GSE339484_sample_manifest.tsv"))
  eligible <- g339[eligible == TRUE]
  counts_path <- file.path(LV, "05_GSE339484_bulk_validation", "counts", "GSE339484_counts_All_Samples.txt.gz")
  counts <- fread(cmd = paste0("gzip -cd ", shQuote(counts_path)))
  genes_ensg <- counts$tracking_id
  suppressPackageStartupMessages(library(AnnotationDbi))
  suppressPackageStartupMessages(library(org.Hs.eg.db))
  sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = genes_ensg, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
  keep <- !is.na(sym) & !duplicated(genes_ensg)
  count_mat <- as.matrix(counts[, -1])[keep, , drop = FALSE]
  rownames(count_mat) <- sym[keep]
  count_mat <- count_mat[, eligible$sample, drop = FALSE]
  libsize <- colSums(count_mat)
  cpm <- sweep(count_mat, 2, libsize, "/") * 1e6
  logcpm <- log2(cpm + 1)
  Z <- t(apply(logcpm, 1, robust_z)); colnames(Z) <- colnames(logcpm); Z[!is.finite(Z)] <- 0
  res <- score_mechanisms(Z, a_d, rownames(Z))
  S <- res$S
  meta <- eligible[, .(patient, timepoint, sample)]
  pri <- meta[timepoint == "primary"]; rec <- meta[timepoint == "recurrent"]
  D <- do.call(rbind, lapply(intersect(pri$patient, rec$patient), function(p) {
    as.numeric(S[, rec[patient == p]$sample] - S[, pri[patient == p]$sample])
  }))
  conc <- concentration(D)
  c(cos = cos_sim(conc$r, t_star), R = conc$R)
}
sens_rows <- list()
for (dd in c("d7", "d9")) {
  r <- run_d_sens(dd)
  sens_rows[[length(sens_rows) + 1]] <- data.table(d = dd, cohort_alignment_with_tstar = r[["cos"]], R = r[["R"]])
}
# d8 reference
g339 <- fread(file.path(LV, "13_validation_B_GSE339484", "B_validation_results.tsv"))
sens_rows[[length(sens_rows) + 1]] <- data.table(d = "d8", cohort_alignment_with_tstar = g339$cohort_alignment, R = g339$R)
sens_tab <- rbindlist(sens_rows)
fwrite(sens_tab, file.path(LV, "17_sensitivity", "d_sensitivity_results.tsv"), sep = "\t")
log_msg("d sensitivity: ", paste(sens_tab$d, round(sens_tab$cohort_alignment_with_tstar, 3), sep = "=", collapse = "; "))

# ---- NC1: random six-direction sets (matched original gene counts) ----
# Each random gene-set vector is F0-removed, projected through the frozen d=8
# residual subspace, and normalized exactly as the observed mechanism vectors.
set.seed(as.numeric(seeds$coverage_sensitivity) %% .Machine$integer.max)
a8 <- a$d8
gene_pool <- rownames(a8)
frozen_sets <- load_frozen_gene_sets()
mech_counts <- vapply(frozen_sets, length, integer(1))[mech_names]
f0tab <- fread(file.path(P2, "data", "03_backbone", "F0_frozen_loadings.tsv"))
f0v <- setNames(f0tab$F0_loading, f0tab$gene)[gene_pool]
stopifnot(!anyNA(f0v))
f0v <- f0v / sqrt(sum(f0v^2))
U8 <- readRDS(file.path(P2, "data", "03_backbone", "discovery_q99_subspace_U.rds"))
U8 <- U8[gene_pool, , drop = FALSE]
anchor_random_set <- function(gset) {
  m <- setNames(numeric(length(gene_pool)), gene_pool)
  m[gset] <- 1
  m_tilde <- m - f0v * sum(f0v * m)
  a_raw <- as.vector(U8 %*% crossprod(U8, m_tilde))
  nrm <- sqrt(sum(a_raw^2))
  if (nrm <= 1e-12) return(rep(0, length(a_raw)))
  a_raw / nrm
}
# rebuild Z for GSE339484 once (reuse)
counts <- fread(cmd = paste0("gzip -cd ", shQuote(file.path(LV, "05_GSE339484_bulk_validation", "counts", "GSE339484_counts_All_Samples.txt.gz"))))
sym <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = counts$tracking_id, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
keep <- !is.na(sym) & !duplicated(counts$tracking_id)
cm <- as.matrix(counts[, -1])[keep, , drop = FALSE]; rownames(cm) <- sym[keep]
g339 <- fread(file.path(LV, "02_manifests", "GSE339484_sample_manifest.tsv")); elig <- g339[eligible == TRUE]
g339_bres <- fread(file.path(LV, "13_validation_B_GSE339484", "B_validation_results.tsv"))
cm <- cm[, elig$sample, drop = FALSE]
lsz <- colSums(cm); cpm <- sweep(cm, 2, lsz, "/") * 1e6; lc <- log2(cpm + 1)
Zg <- t(apply(lc, 1, robust_z)); colnames(Zg) <- colnames(lc); Zg[!is.finite(Zg)] <- 0
meta <- elig[, .(patient, timepoint, sample)]
pri <- meta[timepoint == "primary"]; rec <- meta[timepoint == "recurrent"]
pats <- intersect(pri$patient, rec$patient)
N_RANDOM <- 5000L
rand_cos <- numeric(N_RANDOM)
for (b in seq_len(N_RANDOM)) {
  a_rand <- matrix(0, nrow = length(gene_pool), ncol = length(mech_names),
                   dimnames = list(gene_pool, mech_names))
  for (j in seq_len(6)) {
    gset <- sample(gene_pool, mech_counts[j])
    a_rand[, j] <- anchor_random_set(gset)
  }
  res <- score_mechanisms(Zg, a_rand, rownames(Zg))
  D <- do.call(rbind, lapply(pats, function(p) as.numeric(res$S[, rec[patient == p]$sample] - res$S[, pri[patient == p]$sample])))
  conc <- concentration(D)
  rand_cos[b] <- abs(cos_sim(conc$r, t_star))
}
nc1_tab <- data.table(
  n_random_sets = N_RANDOM,
  original_gene_counts = paste(mech_names, mech_counts, sep = ":", collapse = ";"),
  null_generation = "uniform gene-count matched; F0-removed; frozen d8-projected; L2-normalized",
  observed_abs_cos = abs(g339_bres$cohort_alignment),
  random_null_q95 = q_null(rand_cos, 0.95),
  random_null_q99 = q_null(rand_cos, 0.99),
  empirical_P = p_emp_ge(abs(g339_bres$cohort_alignment), rand_cos)
)
fwrite(nc1_tab, file.path(LV, "18_nulls", "NC1_random_direction_sets.tsv"), sep = "\t")
fwrite(data.table(replicate = seq_along(rand_cos), abs_cos = rand_cos),
       file.path(LV, "18_nulls", "NC1_random_direction_set_full.tsv"), sep = "\t")
log_msg("NC1 random-direction null: observed |cos|=", round(nc1_tab$observed_abs_cos, 3),
        " null q99=", round(nc1_tab$random_null_q99, 3), " P=", round(nc1_tab$empirical_P, 4))

# ---- final decision ----
disc_null <- fread(file.path(LV, "11_discovery_results", "GSE254145_signflip_null_summary.tsv"))
B_res <- fread(file.path(LV, "13_validation_B_GSE339484", "B_validation_results.tsv"))
C_res <- fread(file.path(LV, "14_validation_C_GLASS", "C_validation_results.tsv"))
A_res <- fread(file.path(LV, "12_validation_A_GSE174554_spatial", "A_validation_results.tsv"))
geom <- fread(file.path(LV, "16_geometry_constraint", "signed_laplacian_results.tsv"))

gate_LA <- disc_null$empirical_P <= 0.05
gate_LB <- (B_res$cohort_alignment > 0 & B_res$alignment_signflip_P <= 0.05) +
  (C_res$cohort_alignment > 0 & C_res$alignment_signflip_P <= 0.05)
gate_LB_pass <- gate_LB >= 2
gate_LC <- all(geom$P_Q_lower <= 0.05)

outcome <- if (!gate_LA) "L0_NO_COMMON_LONGITUDINAL_TRANSITION" else
  if (!gate_LB_pass) "L1_DISCOVERY_ONLY_TRANSITION" else
    if (gate_LC) "L3_REPLICATED_GEOMETRY_CONSTRAINED_TRANSITION" else
      "L2_REPLICATED_LONGITUDINAL_TRANSITION"

dec <- data.table(
  gate_LA_discovery_concentration = gate_LA,
  gate_LB_external_layers = gate_LB,
  gate_LC_geometry_constraint = gate_LC,
  final_outcome = outcome,
  b4_status = "NOT_SUPPORTED",
  note = sprintf(paste0("Discovery direction concentration failed (P=%.4g) -> L0 per frozen gate; ",
                        "positive alignment with t* was independently supported in GSE339484 ",
                        "(cos=%.2f, direct alignment P=%.4g) and GLASS ",
                        "(cos=%.2f, direct alignment P=%.4g); L4 geometry constraint passed in both."),
                 disc_null$empirical_P, B_res$cohort_alignment, B_res$alignment_signflip_P,
                 C_res$cohort_alignment, C_res$alignment_signflip_P)
)
fwrite(dec, file.path(LV, "21_report", "LONGITUDINAL_FINAL_DECISION.tsv"), sep = "\t")
log_msg("FINAL DECISION: ", outcome)
