# 12c_scoring_method_audit.R
# Step 12C: factor scoring method audit. Distinguish LOADINGS from SCORE
# COEFFICIENTS. Compare loadings-projection vs regression vs Bartlett vs
# Anderson-Rubin scoring on the SHARED-FIELD-ADJUSTED RESIDUAL expression
# for K=2 (and record K=3-5 as supplementary).
source("R/audit_shared_utils.R")
audit_init()

outdir <- file.path(AUDIT_ROOT, "results", "12c_scoring")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

resid <- load_residuals()
# meta residual correlation matrix (patient-level)
gene_order <- analysis_gene_order()
patients <- unique(vapply(resid, function(x) x$patient, character(1)))
resid_mats <- lapply(patients, function(pt) patient_residual_cor(resid, pt, gene_order))
names(resid_mats) <- patients
meta_res <- meta_cor_from_patient_matrices(resid_mats, gene_order)
fwrite(as.data.table(meta_res, keep.rownames = "gene"),
       file.path(outdir, "residual_meta_correlation.tsv"), sep = "\t")

run_fa_07I <- function(mat, K) {
  ev <- eigen(mat, symmetric = TRUE)
  U <- ev$vectors[, seq_len(K), drop = FALSE]
  Lv <- ev$values[seq_len(K)]; Lv[Lv < 0] <- 0
  loadings <- U %*% diag(sqrt(Lv), K)
  rownames(loadings) <- rownames(mat)
  colnames(loadings) <- paste0("F", seq_len(K))
  if (K > 1) { rot <- varimax(loadings); return(unclass(rot$loadings)) }
  loadings
}

methods <- c("loadings_projection", "regression", "Bartlett", "Anderson-Rubin")
rows <- list()
for (K in 2:5) {
  L <- run_fa_07I(meta_res, K)
  # per-patient scores with each method; pooled geometry
  for (m in methods) {
    F1v <- numeric(); F2v <- numeric(); F3v <- numeric(); F4v <- numeric(); F5v <- numeric()
    for (pt in patients) {
      secs_p <- resid[vapply(resid, function(x) x$patient == pt, logical(1))]
      for (r in secs_p) {
        if (m == "loadings_projection") {
          S <- score_loading_projection(r$residual, L)
        } else {
          S <- score_psych(r$residual, L, method = m)
        }
        if (is.null(S)) next
        if (K >= 1) F1v <- c(F1v, S[1, ])
        if (K >= 2) F2v <- c(F2v, S[2, ])
        if (K >= 3) F3v <- c(F3v, S[3, ])
        if (K >= 4) F4v <- c(F4v, S[4, ])
        if (K >= 5) F5v <- c(F5v, S[5, ])
      }
    }
    cors <- if (K == 1) NA_real_ else cor(F1v, F2v, use = "pairwise.complete.obs")
    if (K >= 2) {
      S_all <- cbind(F1v, F2v)
      ev <- eigen(cov(S_all, use = "pairwise.complete.obs"), symmetric = TRUE, only.values = TRUE)$values
      ev[ev < 0] <- 0
      eff <- effective_rank(ev)
    } else eff <- 1
    rows[[length(rows) + 1]] <- data.table(
      K = K, method = m,
      r_F1F2 = if (K >= 2) cors else NA_real_,
      eff_rank = eff,
      var_F1 = var(F1v, na.rm = TRUE),
      var_F2 = if (K >= 2) var(F2v, na.rm = TRUE) else NA_real_,
      n_scores = length(F1v)
    )
  }
}
tab <- rbindlist(rows)
fwrite(tab, file.path(outdir, "Table_12C_scoring_method_comparison.tsv"), sep = "\t")
log_msg("12C: scoring method comparison (K=2 primary)")
print(tab[K == 2])

# K=2 diagnostic
k2 <- tab[K == 2]
load_proj_r <- k2[method == "loadings_projection"]$r_F1F2
reg_r <- k2[method == "regression"]$r_F1F2
bart_r <- k2[method == "Bartlett"]$r_F1F2
ar_r <- k2[method == "Anderson-Rubin"]$r_F1F2
diag <- if (isTRUE(abs(load_proj_r) > 0.99) && isTRUE(abs(reg_r) < 0.9) && isTRUE(abs(bart_r) < 0.9)) {
  "SCORING_METHOD_MATTERS: loadings projection collapses; regression/Bartlett do not"
} else if (isTRUE(abs(load_proj_r) > 0.99) && (isTRUE(abs(reg_r) > 0.9) || isTRUE(abs(bart_r) > 0.9))) {
  "COLLAPSE_PERSISTS_ACROSS_SCORING_METHODS"
} else {
  "LOADINGS_PROJECTION_NOT_COLLAPSED"
}
writeLines(toJSON(list(diagnosis = diag,
                       loadings_projection_r = load_proj_r,
                       regression_r = reg_r,
                       bartlett_r = bart_r,
                       anderson_rubin_r = ar_r), auto_unbox = TRUE, pretty = TRUE),
           file.path(outdir, "scoring_diagnosis.json"))
saveRDS(list(meta_res = meta_res, resid_mats = resid_mats, patients = patients,
             gene_order = gene_order, tab = tab, diagnosis = diag),
        file.path(outdir, "scoring_12c.rds"))
audit_log("12C", "scoring method audit", status = "PASS", notes = diag)
log_msg("12C complete:", diag)
