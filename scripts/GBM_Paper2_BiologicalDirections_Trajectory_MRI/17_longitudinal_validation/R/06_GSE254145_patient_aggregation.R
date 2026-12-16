# 06_GSE254145_patient_aggregation.R - AOI -> patient x timepoint x compartment -> patient x timepoint
source("R/longitudinal_utils.R")
log_msg("START 06 GSE254145 patient aggregation")

sc <- readRDS(file.path(LV, "11_discovery_results", "GSE254145_scores.rds"))
S <- sc$S; meta <- as.data.table(sc$meta)
mech <- rownames(S)
meta[, patient_id := as.character(patient_id)]
meta[, timepoint := as.character(timepoint)]
meta[, compartment := as.character(compartment)]

# within compartment: median across AOIs -> patient x timepoint x compartment
keys <- unique(meta[, .(patient_id, timepoint, compartment)])
rows <- list()
for (k in seq_len(nrow(keys))) {
  p <- keys$patient_id[k]; tp <- keys$timepoint[k]; cp <- keys$compartment[k]
  ix <- which(meta$patient_id == p & meta$timepoint == tp & meta$compartment == cp)
  if (length(ix) == 0) next
  med <- apply(S[, ix, drop = FALSE], 1, median)
  d <- data.table(patient_id = p, timepoint = tp, compartment = cp, n_AOI = length(ix))
  for (j in mech) d[[j]] <- as.numeric(med[j])
  rows[[length(rows) + 1]] <- d
}
ptc <- rbindlist(rows, fill = TRUE)
fwrite(ptc, file.path(LV, "11_discovery_results", "GSE254145_patient_timepoint_compartment_scores.tsv"), sep = "\t")

# patient x timepoint: equal-weight mean across compartments present at BOTH timepoints per patient
pat_rows <- list()
for (p in unique(ptc$patient_id)) {
  pdat <- ptc[patient_id == p]
  avail_pri <- pdat[timepoint == "primary"]$compartment
  avail_rec <- pdat[timepoint == "recurrent"]$compartment
  common <- intersect(avail_pri, avail_rec)
  if (length(common) == 0) next
  pri <- pdat[timepoint == "primary" & compartment %in% common]
  rec <- pdat[timepoint == "recurrent" & compartment %in% common]
  m_pri <- colMeans(as.matrix(pri[, mech, with = FALSE]))
  m_rec <- colMeans(as.matrix(rec[, mech, with = FALSE]))
  d1 <- data.table(patient_id = p, timepoint = "primary", compartments_used = paste(common, collapse = "+"))
  d2 <- data.table(patient_id = p, timepoint = "recurrent", compartments_used = paste(common, collapse = "+"))
  for (j in mech) { d1[[j]] <- as.numeric(m_pri[j]); d2[[j]] <- as.numeric(m_rec[j]) }
  pat_rows[[length(pat_rows) + 1]] <- d1
  pat_rows[[length(pat_rows) + 1]] <- d2
}
pt <- rbindlist(pat_rows, fill = TRUE)
fwrite(pt, file.path(LV, "11_discovery_results", "GSE254145_patient_timepoint_scores.tsv"), sep = "\t")
saveRDS(pt, file.path(LV, "11_discovery_results", "GSE254145_patient_timepoint.rds"))
log_msg("patient x timepoint aggregation done; paired patients: ", uniqueN(pt$patient_id))
audit_log("06_GSE254145_patient_aggregation", "GSE254145", "aggregation",
          n_patients = uniqueN(pt$patient_id), n_pairs = uniqueN(pt$patient_id), status = "PASS")