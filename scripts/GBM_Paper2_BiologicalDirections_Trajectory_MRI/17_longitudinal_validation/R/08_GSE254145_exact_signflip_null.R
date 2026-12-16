# 08_GSE254145_exact_signflip_null.R - exact paired sign-flip null for R (2^N if <= 1,048,576)
source("R/longitudinal_utils.R")
log_msg("START 08 GSE254145 exact sign-flip null")

disc <- readRDS(file.path(LV, "11_discovery_results", "GSE254145_discovery_direction.rds"))
D <- disc$delta
N <- nrow(D)
stopifnot(2^N <= 1048576)
flip <- signflip_null(D, seed_key = "gse254145_signflip")
R_null <- flip$R_null
obs_R <- concentration(D)$R
P <- flip$P
null_tab <- data.table(replicate = seq_along(R_null), R_null = R_null)
fwrite(null_tab, file.path(LV, "18_nulls", "GSE254145_signflip_null_exact.tsv"), sep = "\t")
summary_tab <- data.table(N_patients = N, observed_R = obs_R, null_q95 = q_null(R_null, 0.95),
                          null_q99 = q_null(R_null, 0.99), empirical_P = P, n_configurations = length(R_null))
fwrite(summary_tab, file.path(LV, "11_discovery_results", "GSE254145_signflip_null_summary.tsv"), sep = "\t")
log_msg("exact sign-flip null: N=", N, " configurations=", length(R_null),
        " observed R=", round(obs_R, 4), " P=", round(P, 4))
audit_log("08_GSE254145_exact_signflip_null", "GSE254145", "null", n_patients = N, n_pairs = N,
          seed = "exact", status = "PASS", notes = paste0("P=", round(P, 4)))
