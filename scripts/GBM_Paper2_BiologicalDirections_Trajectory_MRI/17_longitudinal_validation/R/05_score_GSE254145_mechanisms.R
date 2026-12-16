# 05_score_GSE254145_mechanisms.R - frozen six-mechanism scoring + L1-weight coverage
source("R/longitudinal_utils.R")
log_msg("START 05 score GSE254145 mechanisms")

prep <- readRDS(file.path(LV, "11_discovery_results", "GSE254145_prepared.rds"))
a <- load_frozen_directions()
cov_rules <- yaml::read_yaml(file.path(LV, "00_config", "coverage_rules.yml"))

res <- score_mechanisms(prep$Z, a$d8, rownames(prep$Z))
S <- res$S                       # 6 x n_AOI
coverage <- res$coverage         # per mechanism (fraction of |a| retained)
names(coverage) <- colnames(a$d8)

# interpretability per mechanism
interp <- data.table(mechanism = names(coverage), coverage = coverage)
interp[, status := ifelse(coverage >= cov_rules$primary_interpretable, "PRIMARY_INTERPRETABLE",
                          ifelse(coverage >= cov_rules$sensitivity_only, "SENSITIVITY_ONLY", "NOT_INTERPRETABLE"))]
fwrite(interp, file.path(LV, "11_discovery_results", "GSE254145_mechanism_coverage.tsv"), sep = "\t")

meta <- prep$meta
score_dt <- data.table(
  dataset = "GSE254145",
  patient_id = meta$patient_id,
  sample_id = meta$sample,
  timepoint = meta$timepoint,
  compartment = meta$compartment,
  probe_batch = meta$probe_batch,
  replicate_id = seq_len(nrow(meta))
)
for (j in rownames(S)) score_dt[[j]] <- S[j, ]
fwrite(score_dt, file.path(LV, "11_discovery_results", "mechanism_scores.tsv"), sep = "\t")
saveRDS(list(S = S, coverage = coverage, meta = meta),
        file.path(LV, "11_discovery_results", "GSE254145_scores.rds"))
log_msg("GSE254145 scores computed; coverage: ", paste(names(coverage), round(coverage, 3), sep = "=", collapse = "; "))
audit_log("05_score_GSE254145_mechanisms", "GSE254145", "scoring",
          mechanism_coverage = paste(round(coverage, 3), collapse = ","), status = "PASS")