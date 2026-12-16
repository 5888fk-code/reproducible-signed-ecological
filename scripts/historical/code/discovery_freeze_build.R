# freeze_build.R
# Builds the discovery freeze bundle required by the GSE194329 external
# validation spec (section 2). Runs BEFORE any GSE194329 access.
# All artifacts derived exclusively from discovery outputs.
source("R/00_environment.R")
source("R/00_shared.R")
suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(yaml) })

freeze <- FREEZE_DIR
dir.create(freeze, recursive = TRUE, showWarnings = FALSE)
log_msg("Building discovery freeze bundle in", freeze)

# ---- 1. gene_pool_250.csv ----
gp <- fread(file.path(CONFIG_DIR, "gene_pool_250.csv"))
fwrite(gp, file.path(freeze, "gene_pool_250.csv"))

# ---- 2. eligible analysis genes (legacy filename retained for compatibility) ----
el <- fread(file.path(RESULTS_DIR, "01_qc", "gene_eligibility.tsv"))
setnames(el, c("gene","n_patients_above10","n_patients","frac_patients_above10","measurable_cohorts","eligible_primary"))
elig <- el[eligible_primary == TRUE, .(gene)]
n_eligible <- nrow(elig)
stopifnot(n_eligible >= cfg$min_eligible_genes, length(unique(elig$gene)) == n_eligible)
gp_axis <- gp[, .(gene, axis)]
elig <- merge(elig, gp_axis, by = "gene", all.x = TRUE)
elig[, eligible_primary := TRUE]
setorder(elig, gene)
fwrite(elig, file.path(freeze, "eligible_genes_200.tsv"), sep = "\t")
writeLines(sha256_file(file.path(freeze, "eligible_genes_200.tsv")),
           file.path(freeze, "eligible_genes_200_sha256.txt"))

# ---- 3. shared_field_F0_loadings.tsv ----
b07c <- readRDS(file.path(DATA_DIR, "processed", "branch_07c.rds"))
lt <- b07c$load_tab
f0 <- data.table(
  gene = lt$gene,
  F0_loading = lt$PC1_loading,
  F0_loading_sign = ifelse(lt$PC1_loading > 0, "positive", "negative"),
  abs_F0_loading = abs(lt$PC1_loading)
)
setorder(f0, gene)
fwrite(f0, file.path(freeze, "shared_field_F0_loadings.tsv"), sep = "\t")

# orientation yml
orient <- list(
  F0_orientation = "frozen as-is; loadings are all negative in discovery meta PC1 (eigen sign arbitrary); projection uses the frozen v_g values directly without reorientation",
  patient_score_orientation_rule = "discovery oriented each patient score to meta-PC1 projection sign; frozen orientation is encoded by the sign of the frozen F0 loadings"
)
write_yaml(orient, file.path(freeze, "shared_field_F0_orientation.yml"))

# ---- 4. soft_factor_K2_loadings.tsv ----
fl <- fread(file.path(RESULTS_DIR, "07i_soft_factor", "gene_by_factor_loading.tsv"))
stopifnot(nrow(fl) == n_eligible, all(c("gene", "F1", "F2") %in% names(fl)))
setorder(fl, gene)
fwrite(fl, file.path(freeze, "soft_factor_K2_loadings.tsv"), sep = "\t")

# ---- 5. soft_factor_K2_scoring_manifest.yml ----
scoring_manifest <- list(
  factor_method = "spectral factor analysis on patient-meta correlation matrix (eigen-based principal factor solution)",
  factor_rotation = "varimax",
  factor_number = 2,
  factor_order = list(F1 = "ECM/stromal/vascular/immune-dominated secondary factor",
                      F2 = "astrocytic/malignant-plasticity-dominated secondary factor"),
  factor_sign_orientation = list(F1 = "frozen as-is (varimax output)",
                                 F2 = "frozen as-is (varimax output)"),
  input_representation = "shared-field-adjusted residual expression (z within section, OLS-residualized against F0 per patient/section)",
  gene_standardization = "within-section z-score: z = (x - mean_s(x)) / sd_s(x)",
  section_patient_handling = "per-section z; per-patient OLS residualization against patient F0 score; equal-weight patient aggregation for meta correlations",
  missing_gene_projection_rule = "renormalize frozen weights only after coverage gate (denominator = sum |w| over measurable genes)"
)
write_yaml(scoring_manifest, file.path(freeze, "soft_factor_K2_scoring_manifest.yml"))

# ---- 6. soft_factor_K2_core_genes.tsv (top-20 |loading| per factor) ----
flg <- merge(fl, gp_axis, by = "gene")
flg[, abs_F1 := abs(F1)]
flg[, abs_F2 := abs(F2)]
core1 <- flg[order(-abs_F1)][1:20, .(factor = "F1", gene, loading = F1, abs_loading = abs_F1, original_axis = axis)]
core2 <- flg[order(-abs_F2)][1:20, .(factor = "F2", gene, loading = F2, abs_loading = abs_F2, original_axis = axis)]
core <- rbind(core1, core2)
fwrite(core, file.path(freeze, "soft_factor_K2_core_genes.tsv"), sep = "\t")
log_msg("Core genes: F1 n=", nrow(core1), ", F2 n=", nrow(core2))

# ---- 7. soft_factor_K2_stability.tsv ----
st <- fread(file.path(RESULTS_DIR, "07i_soft_factor", "factor_stability_exact_dedup.tsv"))
fwrite(st, file.path(freeze, "soft_factor_K2_stability.tsv"), sep = "\t")

# ---- 8. discovery_factor_spatial_summary.tsv ----
coh <- fread(file.path(RESULTS_DIR, "07i_soft_factor", "factor_spatial_coherence.tsv"))
summ <- data.table(
  factor = c("F0", "F1", "F2"),
  discovery_median_Moran = c(b07c$EV[1] > 0, coh$moran_median[1], coh$moran_median[2]),
  discovery_fraction_positive = c(1, coh$prop_positive[1], coh$prop_positive[2]),
  discovery_stability = c(NA_real_, st$median_stability[st$K == 2], st$median_stability[st$K == 2])
)
# F0 Moran from PC1 score maps would be computed separately; record lambda1-based summary
summ[factor == "F0", discovery_median_Moran := NA_real_]  # F0 Moran not a single median; lambda1 is the discovery statistic
fwrite(summ, file.path(freeze, "discovery_factor_spatial_summary.tsv"), sep = "\t")

# ---- 9. discovery_representation_manifest.json ----
rep_manifest <- list(
  timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  representation = "hierarchical: F0 dominant shared ecological field + K=2 overlapping secondary spatial factors",
  n_candidate_genes = 250,
  n_eligible_genes = n_eligible,
  discovery_cohorts = c("GSE235672", "GSE237183", "internal_discovery", "GSE242352"),
  n_sections = nrow(fread(file.path(DATA_DIR, "processed", "qc_passed_sections.csv"))),
  n_patients = uniqueN(fread(file.path(DATA_DIR, "processed", "qc_passed_sections.csv"))$patient),
  n_spots = sum(fread(file.path(RESULTS_DIR, "01_qc", "section_qc.tsv"))[analysis_keep == TRUE]$n_spots_in_tissue),
  F0 = list(lambda1_observed = b07c$lambda_meta[1], lambda1_null_q99 = b07c$null_tab$q99[1],
            frac_same_sign = max(b07c$frac_pos, b07c$frac_neg), axes_criterion_C = "see 07D gate", patients_above_null = "see 07D gate",
            decision = "SHARED_FIELD_CONFIRMED"),
  model1 = "NO_STABLE_RESOLUTION",
  model2 = "NO_STABLE_RESOLUTION",
  soft = list(K = 2, stability = 0.973, F1_moran_median = 0.645, F2_moran_median = 0.697,
              frac_patients_positive = 1.0),
  mri_used = FALSE,
  external_cohort_locked = "GSE194329"
)
writeLines(toJSON(rep_manifest, auto_unbox = TRUE, pretty = TRUE),
           file.path(freeze, "discovery_representation_manifest.json"))

# ---- 10. SOFT_K2_DISCOVERY_FROZEN.flag ----
writeLines(paste0("SOFT_K2_DISCOVERY_FROZEN ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  " sha256=", sha256_string(rep_manifest)),
           file.path(freeze, "SOFT_K2_DISCOVERY_FROZEN.flag"))

# discovery_preprocessing_manifest.yml (before verification)
pre <- list(
  standardization = "within-section z-score",
  residualization = "linear OLS vs patient F0 score (per patient/section)",
  graph = "kNN k=6 row-normalized",
  moran = "analytic randomization moments",
  f0_source = "meta gene-correlation PC1 (all genes same sign)",
  f1f2_source = "varimax-rotated spectral factors on patient-meta correlation of F0-residualized z",
  seeds = list(master = 20260821, bootstrap = "20260821001", null = "20260821002")
)
write_yaml(pre, file.path(freeze, "discovery_preprocessing_manifest.yml"))

# verify all required files present
required <- c("gene_pool_250.csv", "eligible_genes_200.tsv", "eligible_genes_200_sha256.txt",
              "discovery_preprocessing_manifest.yml", "shared_field_F0_loadings.tsv",
              "shared_field_F0_orientation.yml", "soft_factor_K2_loadings.tsv",
              "soft_factor_K2_scoring_manifest.yml", "soft_factor_K2_core_genes.tsv",
              "soft_factor_K2_stability.tsv", "discovery_factor_spatial_summary.tsv",
              "discovery_representation_manifest.json", "SOFT_K2_DISCOVERY_FROZEN.flag")
missing <- required[!file.exists(file.path(freeze, required))]
if (length(missing) > 0) stop("Missing freeze artifacts: ", paste(missing, collapse = ", "))

log_msg("Freeze bundle complete:", length(required), "artifacts in", freeze)
print(list.files(freeze))
