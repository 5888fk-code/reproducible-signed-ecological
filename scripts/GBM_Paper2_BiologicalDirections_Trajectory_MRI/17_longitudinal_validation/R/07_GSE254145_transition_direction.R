# 07_GSE254145_transition_direction.R - delta vectors, mean resultant R, frozen discovery direction t*
source("R/longitudinal_utils.R")
log_msg("START 07 GSE254145 transition direction")

pt <- as.data.table(readRDS(file.path(LV, "11_discovery_results", "GSE254145_patient_timepoint.rds")))
for (c in c("patient_id", "timepoint", "compartments_used")) pt[[c]] <- as.character(pt[[c]])
pri <- pt[timepoint == "primary"]
rec <- pt[timepoint == "recurrent"]

delta_rows <- list()
for (p in unique(pri$patient_id)) {
  if (!(p %in% rec$patient_id)) next
  s_pri <- as.numeric(pri[patient_id == p][1, ..mech_names])
  s_rec <- as.numeric(rec[patient_id == p][1, ..mech_names])
  comp_used <- pri[patient_id == p]$compartments_used[1]
  d <- data.table(patient_id = p, compartments_used = comp_used)
  dv <- setNames(s_rec - s_pri, mech_names)
  for (j in mech_names) d[[j]] <- as.numeric(dv[j])
  delta_rows[[length(delta_rows) + 1]] <- d
}
delta <- rbindlist(delta_rows)
setcolorder(delta, c("patient_id", "compartments_used", mech_names))
fwrite(delta, file.path(LV, "11_discovery_results", "GSE254145_patient_transition_vectors.tsv"), sep = "\t")

D <- as.matrix(delta[, ..mech_names])
rownames(D) <- delta$patient_id
conc <- concentration(D)
t_star <- conc$r / sqrt(sum(conc$r^2))
names(t_star) <- mech_names
saveRDS(list(delta = D, R = conc$R, r = conc$r, t_star = t_star, zero_patients = conc$zero_patients),
        file.path(LV, "11_discovery_results", "GSE254145_discovery_direction.rds"))
fwrite(data.table(mechanism = names(t_star), t_star = t_star, delta_median = apply(D, 2, median)),
       file.path(LV, "11_discovery_results", "GSE254145_frozen_direction_components.tsv"), sep = "\t")
log_msg("discovery R = ", round(conc$R, 4), "; t* = ", paste(names(t_star), round(t_star, 3), sep = ":", collapse = "; "))
audit_log("07_GSE254145_transition_direction", "GSE254145", "transition", n_patients = nrow(D),
          n_pairs = nrow(D), status = "PASS",
          notes = paste0("R=", round(conc$R, 4), " t*=", paste(round(t_star, 3), collapse = ",")))