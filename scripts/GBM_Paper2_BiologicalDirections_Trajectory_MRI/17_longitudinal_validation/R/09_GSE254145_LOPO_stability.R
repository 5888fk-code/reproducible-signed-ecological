# 09_GSE254145_LOPO_stability.R - leave-one-patient-out direction stability
source("R/longitudinal_utils.R")
log_msg("START 09 GSE254145 LOPO stability")

disc <- readRDS(file.path(LV, "11_discovery_results", "GSE254145_discovery_direction.rds"))
D <- disc$delta; t_star <- disc$t_star
lop <- lopo_stability(D, t_star)
rows <- lapply(names(lop), function(p) {
  x <- lop[[p]]
  data.table(left_out_patient = p, cosine_with_tstar = x$cos,
             t_i = paste(round(x$t, 3), collapse = ";"))
})
lop_tab <- rbindlist(rows)
fwrite(lop_tab, file.path(LV, "11_discovery_results", "GSE254145_LOPO_stability.tsv"), sep = "\t")
cos_vals <- lop_tab$cosine_with_tstar
# patient dominance: how much does each patient's removal change R?
R_full <- disc$R
R_dom <- sapply(names(lop), function(p) {
  keep <- setdiff(rownames(D), p)
  r <- colMeans(D[keep, , drop = FALSE] / sqrt(rowSums(D[keep, , drop = FALSE]^2)))
  sqrt(sum(r^2))
})
dom_tab <- data.table(left_out_patient = names(R_dom), R_without = R_dom,
                      delta_R = R_full - R_dom)
fwrite(dom_tab, file.path(LV, "11_discovery_results", "GSE254145_LOPO_R_dominance.tsv"), sep = "\t")
log_msg("LOPO: min cosine=", round(min(cos_vals), 3), "; max |delta R|=", round(max(abs(dom_tab$delta_R)), 4))
audit_log("09_GSE254145_LOPO_stability", "GSE254145", "stability", n_patients = nrow(D),
          status = "PASS", notes = paste0("mincos=", round(min(cos_vals), 3), " maxdR=", round(max(abs(dom_tab$delta_R)), 4)))