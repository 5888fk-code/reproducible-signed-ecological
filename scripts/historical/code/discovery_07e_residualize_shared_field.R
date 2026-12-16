# 07e_residualize_shared_field.R
# Model 2 residualization (spec section 6). Runs ONLY if SHARED_FIELD_CONFIRMED.
# For each patient and eligible gene: X_g = alpha + beta * F_p + eps; R = eps.
# Primary residualization is linear OLS. No nonlinear terms.
source("R/00_environment.R")
source("R/00_shared.R")
source("R/07x_shared_branch_utils.R")
suppressPackageStartupMessages({ library(data.table); library(Matrix) })
branch_log_init()

gate <- readRDS(file.path(DATA_DIR, "processed", "branch_07d.rds"))
if (!isTRUE(gate$decision == "SHARED_FIELD_CONFIRMED")) {
  log_msg("07E: SKIPPED - gate decision is", gate$decision, "(not SHARED_FIELD_CONFIRMED)")
  writeLines(toJSON(list(status = "SKIPPED", gate = gate$decision), auto_unbox = TRUE, pretty = TRUE),
             file.path(RESULTS_DIR, "07e_residual", "residualization_skipped.json"))
  quit(save = "no", status = 0)
}

outdir <- file.path(RESULTS_DIR, "07e_residual")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

gene_order <- fread(file.path(DATA_DIR, "processed", "eligible_genes.csv"))$gene
qc_pass <- fread(file.path(DATA_DIR, "processed", "qc_passed_sections.csv"))
patients <- unique(qc_pass$patient)
secs <- load_qc_sections(gene_order)

# shared-field scores per patient per section
score_dt <- fread(file.path(RESULTS_DIR, "07c_shared_field", "shared_field_score_by_spot.tsv"))
# For residualization we need per-patient per-section shared-field score F(x);
# use the patient's shared-field PC1 score at each spot.
# F_p is derived from the patient's OWN PC1 (per spec 3.5 patient-specific score).
# Here we use the meta-orientated patient PC1 score already saved.
log_msg("07E: OLS residualization of", length(gene_order), "genes x", length(patients), "patients")

# coefficients table and per-section residual matrices
coef_rows <- list()
var_retained <- list()
residual_dir <- file.path(outdir, "residual_expression_by_patient_exact_dedup")
dir.create(residual_dir, recursive = TRUE, showWarnings = FALSE)

for (pt in patients) {
  secs_p <- secs[vapply(secs, function(s) s$patient == pt, logical(1))]
  for (sec in secs_p) {
    z <- section_zmat(sec)
    g <- intersect(gene_order, rownames(z))
    sf <- score_dt[patient == pt & section == sec$section]$shared_field_PC1
    if (length(sf) != ncol(z) || length(sf) < 50) next
    F <- sf - mean(sf)
    Fss <- sum(F^2)
    if (Fss == 0) next
    res_mat <- matrix(NA_real_, length(g), ncol(z),
                      dimnames = list(g, colnames(z)))
    for (gi in seq_along(g)) {
      y <- z[g[gi], ]
      y <- y - mean(y)
      beta <- sum(y * F) / Fss
      alpha <- mean(z[g[gi], ])
      eps <- y - beta * F
      # hard QC per spec: finite >= 0.99, SD > 0, n_unique > 5
      if (mean(is.finite(eps)) < 0.99) next
      if (sd(eps) == 0 || !is.finite(sd(eps))) next
      if (length(unique(eps)) <= 5) next
      res_mat[gi, ] <- eps
      coef_rows[[length(coef_rows) + 1]] <- data.table(
        patient = pt, section = sec$section, gene = g[gi],
        alpha = alpha, beta = beta,
        var_total = var(y), var_residual = var(eps, na.rm = TRUE),
        var_retained_frac = var(eps, na.rm = TRUE) / var(y)
      )
    }
    saveRDS(list(patient = pt, section = sec$section, residual = res_mat),
            file.path(residual_dir, paste0("resid_", gsub("[^A-Za-z0-9_.-]", "_",
                                                          paste(pt, sec$section, sep = "__")), ".rds")))
  }
}
coef_tab <- rbindlist(coef_rows)
fwrite(coef_tab, file.path(outdir, "residualization_coefficients.tsv"), sep = "\t")
var_tab <- coef_tab[, .(median_var_retained = median(var_retained_frac, na.rm = TRUE),
                        mean_var_retained = mean(var_retained_frac, na.rm = TRUE),
                        n = .N), by = gene]
fwrite(var_tab, file.path(outdir, "residual_variance_retained.tsv"), sep = "\t")
log_msg("07E: residualization complete;", nrow(coef_tab), "gene-patient-section rows")

saveRDS(list(coef_tab = coef_tab, var_tab = var_tab,
             residual_dir = residual_dir), file.path(DATA_DIR, "processed", "branch_07e.rds"))
branch_log("07E", "COMPLETE", "OLS residualization vs shared field (per patient/section)",
           output_hash = sha256_string(coef_tab[1:min(100, nrow(coef_tab)), .(gene, beta)]))
log_msg("07E complete.")
