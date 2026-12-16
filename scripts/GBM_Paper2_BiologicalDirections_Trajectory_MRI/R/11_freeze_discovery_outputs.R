# 11_freeze_discovery_outputs.R - Phase freeze: hash discovery outputs + set flags
source("R/00_shared.R")
log_msg("START 11 freeze discovery outputs")

freeze_files <- c(
  file.path(ROOT, "02_freeze", "mechanism_direction_gene_sets.tsv"),
  file.path(ROOT, "02_freeze", "mechanism_direction_weights.tsv"),
  file.path(ROOT, "02_freeze", "mechanism_direction_vectors.rds"),
  file.path(ROOT, "02_freeze", "anchored_mechanism_directions.rds"),
  file.path(ROOT, "02_freeze", "mechanism_direction_rationale.md"),
  file.path(ROOT, "02_freeze", "historical_SM2_SM5_exemplars.tsv"),
  file.path(ROOT, "02_freeze", "trajectory_root_rule.yml"),
  file.path(ROOT, "00_config", "paper2_constants.yml"),
  file.path(ROOT, "00_config", "random_seeds.yml"),
  file.path(ROOT, "00_config", "paper2_dataset_roles.yml"),
  file.path(ROOT, "03_paper1_backbone", "backbone_reproduction.rds"),
  file.path(ROOT, "05_discovery_embedding", "mechanism_embedding_observed.tsv"),
  file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_spatial_metrics_section.tsv"),
  file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_spatial_metrics_patient.tsv"),
  file.path(ROOT, "07_discovery_coupling_geometry", "consensus_coupling_matrix.tsv"),
  file.path(ROOT, "07_discovery_coupling_geometry", "coupling_sign_consistency.tsv"),
  file.path(ROOT, "08_discovery_trajectory", "mechanism_peak_positions.tsv"),
  file.path(ROOT, "08_discovery_trajectory", "pairwise_order_consistency.tsv")
)
freeze_files <- freeze_files[file.exists(freeze_files)]
hash_tab <- data.table(
  file = basename(freeze_files),
  sha256 = vapply(freeze_files, sha256_file, character(1)),
  bytes = vapply(freeze_files, file.size, numeric(1))
)
fwrite(hash_tab, file.path(ROOT, "logs", "discovery_freeze_sha256.tsv"), sep = "\t")

writeLines(paste0("PAPER2_DISCOVERY_COMPLETE ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(ROOT, "02_freeze", "PAPER2_DISCOVERY_COMPLETE.flag"))
writeLines(paste0("PAPER2_VALIDATION_SPEC_FROZEN ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(ROOT, "02_freeze", "PAPER2_VALIDATION_SPEC_FROZEN.flag"))
log_msg("COMPLETE 11: discovery freeze hashes + flags written")