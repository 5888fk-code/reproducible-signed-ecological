# 03_freeze_platform_coverage_rules.R - freeze L1-weight coverage gates before expression inspection
source("R/longitudinal_utils.R")
log_msg("START 03 freeze coverage rules")

coverage_rules <- list(
  primary_interpretable = 0.80,
  sensitivity_only = 0.60,
  not_interpretable_below = 0.60,
  primary_gate_mechanisms = 4,
  note = "Coverage_j,D = sum_{g in G_j,D} |a_jg| / sum_{g in G_j} |a_jg| ; gates frozen before any longitudinal expression value is inspected."
)
yaml::write_yaml(coverage_rules, file.path(LV, "00_config", "coverage_rules.yml"))
log_msg("coverage gates frozen: >=0.80 PRIMARY_INTERPRETABLE; 0.60-0.80 SENSITIVITY_ONLY; <0.60 NOT_INTERPRETABLE; min mechanisms for 6D endpoint: 4")
audit_log("03_freeze_platform_coverage_rules", "ALL", "freeze", status = "PASS")