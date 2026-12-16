# 11_unlock_GSE339484.R - gate: discovery freeze must exist before reading validation expression
source("R/longitudinal_utils.R")
log_msg("START 11 unlock GSE339484")
stopifnot(file.exists(file.path(LV, "10_freeze", "LONGITUDINAL_DISCOVERY_FREEZE.flag")))
log_msg("GSE339484 unlocked (discovery freeze present)")