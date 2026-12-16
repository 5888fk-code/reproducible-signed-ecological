# 17_unlock_GLASS.R - gate: validation B complete before GLASS
source("R/longitudinal_utils.R")
log_msg("START 17 unlock GLASS")
stopifnot(file.exists(file.path(LV, "10_freeze", "LONGITUDINAL_DISCOVERY_FREEZE.flag")))
log_msg("GLASS unlocked")