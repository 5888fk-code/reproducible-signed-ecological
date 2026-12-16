# 16_validate_GSE318562_FFPE.R - Validation B sensitivity (FFPE), unlocked after OCT freeze
source("R/validation_utils.R")
log_msg("START 16 validation B FFPE sensitivity")
stopifnot(file.exists(file.path(ROOT, "02_freeze", "OCT_PRIMARY_FROZEN.flag")))

elig <- fread(file.path(ROOT, "data", "03_backbone", "eligible_genes_200.tsv"))$gene
f0tab <- fread(file.path(ROOT, "data", "03_backbone", "F0_frozen_loadings.tsv"))
v_frozen <- setNames(f0tab$F0_loading, f0tab$gene)
a_list <- readRDS(file.path(ROOT, "02_freeze", "anchored_mechanism_directions.rds"))
mech_names <- colnames(a_list[["8"]])
outdir <- file.path(ROOT, "10_validation_B_GSE318562")

secs_all <- load_validation_sections(file.path(ROOT, "data", "06_validation_B", "FFPE_secs.rds"))
ffpe_man <- fread(file.path(ROOT, "01_manifests", "validation_B_FFPE_manifest.tsv"))
secs <- secs_all[names(secs_all) %in% ffpe_man$gsm]
pre <- preprocess_validation(secs, elig, v_frozen, a_list, NULL, NULL, 160)
saveRDS(pre, file.path(outdir, "FFPE_preprocessed.rds"))
if (length(pre) < 4) stop("FFPE gene coverage below interpretability floor")

cov_rows <- lapply(names(pre), function(nm) data.table(section = nm, patient = pre[[nm]]$patient_id,
                                                       n_genes_common = pre[[nm]]$n_genes_common,
                                                       coverage_frac = pre[[nm]]$coverage_frac))
cov_tab <- rbindlist(cov_rows)
fwrite(cov_tab, file.path(outdir, "FFPE_coverage.tsv"), sep = "\t")
log_msg("FFPE coverage min/median:", round(min(cov_tab$coverage_frac), 3), "/", round(median(cov_tab$coverage_frac), 3))

# spatiality per patient per mechanism
sp <- validation_spatial_metrics(pre)
fwrite(sp, file.path(outdir, "FFPE_spatial_metrics_section.tsv"), sep = "\t")
pat_sp <- sp[, .(patient_Moran = mean(Moran_k6, na.rm = TRUE), n_sections = .N), by = .(patient_id, mechanism)]
ffpe_sum <- pat_sp[, .(n_patients = .N, median_patient_Moran = median(patient_Moran, na.rm = TRUE),
                       frac_positive = mean(patient_Moran > 0, na.rm = TRUE)), by = mechanism]
fwrite(ffpe_sum, file.path(outdir, "FFPE_spatial_reproducibility_summary.tsv"), sep = "\t")

# coupling similarity to discovery (fixed metric, no refit)
mats_val <- validation_coupling(pre)
discovery_pat_mats <- readRDS(file.path(ROOT, "07_discovery_coupling_geometry", "patient_coupling_matrices.rds"))
sim <- coupling_similarity_to(mats_val, discovery_pat_mats, mech_names)
fwrite(data.table(similarity_observed = sim$similarity), file.path(outdir, "FFPE_coupling_similarity.tsv"), sep = "\t")
log_msg("FFPE coupling similarity:", round(sim$similarity, 3))

# status decision
n_reproduce <- sum(ffpe_sum$frac_positive >= 0.7 & ffpe_sum$median_patient_Moran > 0)
status <- ifelse(n_reproduce >= cfg$validation_min_mechanisms && sim$similarity > 0.6,
                 "FFPE_SUPPORTS_PRIMARY",
                 ifelse(n_reproduce >= 2 && sim$similarity > 0.3, "FFPE_PARTIAL_SUPPORT",
                        ifelse(n_reproduce == 0 && sim$similarity < 0, "FFPE_NEGATIVE", "FFPE_NOT_INTERPRETABLE")))
decision <- data.table(n_mechanisms_reproduced = n_reproduce, coupling_similarity = sim$similarity, status = status)
fwrite(decision, file.path(outdir, "FFPE_SENSITIVITY_DECISION.tsv"), sep = "\t")
log_msg("COMPLETE 16: FFPE status =", status)