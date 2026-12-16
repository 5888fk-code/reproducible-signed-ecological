# 10_freeze_longitudinal_discovery.R - freeze t*, R, coverage, rules before any validation expression access
source("R/longitudinal_utils.R")
log_msg("START 10 freeze longitudinal discovery")

disc <- readRDS(file.path(LV, "11_discovery_results", "GSE254145_discovery_direction.rds"))
null_sum <- fread(file.path(LV, "11_discovery_results", "GSE254145_signflip_null_summary.tsv"))
cov <- fread(file.path(LV, "11_discovery_results", "GSE254145_mechanism_coverage.tsv"))
lop <- fread(file.path(LV, "11_discovery_results", "GSE254145_LOPO_stability.tsv"))

freeze_dir <- file.path(LV, "10_freeze")
dir.create(freeze_dir, recursive = TRUE, showWarnings = FALSE)

# frozen transition direction
fwrite(data.table(mechanism = names(disc$t_star), t_star = disc$t_star),
       file.path(freeze_dir, "frozen_transition_direction.tsv"), sep = "\t")
saveRDS(disc, file.path(freeze_dir, "discovery_direction.rds"))

# SHA256 of frozen discovery outputs
frozen_files <- c(
  file.path(freeze_dir, "frozen_transition_direction.tsv"),
  file.path(LV, "11_discovery_results", "GSE254145_frozen_direction_components.tsv"),
  file.path(LV, "11_discovery_results", "GSE254145_mechanism_coverage.tsv"),
  file.path(LV, "11_discovery_results", "GSE254145_patient_transition_vectors.tsv"),
  file.path(LV, "11_discovery_results", "GSE254145_signflip_null_summary.tsv"),
  file.path(LV, "11_discovery_results", "GSE254145_LOPO_stability.tsv"),
  file.path(LV, "00_config", "coverage_rules.yml"),
  file.path(LV, "00_config", "random_seeds.yml")
)
htab <- data.table(file = basename(frozen_files), sha256 = vapply(frozen_files, sha256_file, character(1)),
                   bytes = vapply(frozen_files, file.size, numeric(1)))
fwrite(htab, file.path(freeze_dir, "LONGITUDINAL_DISCOVERY_FREEZE_SHA256.tsv"), sep = "\t")

writeLines(paste0("LONGITUDINAL_DISCOVERY_FREEZE ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                  " R=", round(disc$R, 4), " P=", round(null_sum$empirical_P, 4)),
           file.path(freeze_dir, "LONGITUDINAL_DISCOVERY_FREEZE.flag"))
log_msg("LONGITUDINAL DISCOVERY FROZEN: R=", round(disc$R, 4), " P=", round(null_sum$empirical_P, 4),
        " LOPO min cosine=", round(min(lop$cosine_with_tstar), 3))
audit_log("10_freeze_longitudinal_discovery", "GSE254145", "freeze", status = "PASS",
          notes = paste0("R=", round(disc$R, 4), " P=", round(null_sum$empirical_P, 4)))