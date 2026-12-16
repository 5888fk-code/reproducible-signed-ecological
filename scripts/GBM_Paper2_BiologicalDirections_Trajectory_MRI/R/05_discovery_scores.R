# 05_discovery_scores.R - Phase II: patient/spot-level mechanism scores (d=8 primary; d=7,9 saved for sensitivity)
source("R/00_shared.R")
log_msg("START 05 discovery mechanism scores")

manifest <- fread(file.path(ROOT, "01_manifests", "discovery_patient_section_manifest.tsv"))
incl <- manifest[analysis_include == TRUE]
res_dir <- file.path(ROOT, "data", "02_discovery_residual")
raw_dir <- file.path(ROOT, "data", "01_discovery_raw")
a_list <- readRDS(file.path(ROOT, "02_freeze", "anchored_mechanism_directions.rds"))
mech_names <- colnames(a_list[["8"]])
gene_space <- rownames(a_list[["8"]])

score_store <- list()
for (i in seq_len(nrow(incl))) {
  key <- paste0(incl$patient[i], "__", incl$section[i])
  rf <- file.path(res_dir, paste0("resid_", key, ".rds"))
  rsec <- readRDS(rf)
  R <- rsec$residual
  g <- intersect(gene_space, rownames(R))
  # coords from raw counts file
  cf <- file.path(raw_dir, paste0("section_", incl$cohort[i], "__", incl$section[i], ".rds"))
  csec <- readRDS(cf)
  coords <- as.data.table(csec$coords)
  stopifnot(all(colnames(R) %in% coords$barcode))
  ord <- match(colnames(R), coords$barcode)
  coords_s <- coords[ord]
  Rg <- R[g, , drop = FALSE]
  # genes with failed residualization (all-NA rows) contribute zero; record coverage
  n_usable <- sum(apply(Rg, 1, function(r) !anyNA(r)))
  Rg[!is.finite(Rg)] <- 0
  Rg[is.na(Rg)] <- 0
  ag <- lapply(a_list, function(a) a[g, , drop = FALSE])
  sec_scores <- list()
  for (dname in names(ag)) {
    S <- t(ag[[dname]]) %*% Rg
    rownames(S) <- mech_names
    sec_scores[[dname]] <- t(S)
  }
  score_store[[length(score_store) + 1]] <- list(
    cohort = incl$cohort[i], patient = incl$patient[i], section = incl$section[i],
    barcode = colnames(Rg), coords = coords_s,
    scores = sec_scores, n_genes = length(g), n_genes_usable = n_usable
  )
}
saveRDS(score_store, file.path(ROOT, "06_discovery_spatial_reproducibility", "discovery_mechanism_scores.rds"))

# summary table
sum_rows <- list()
for (s in score_store) {
  for (dname in names(s$scores)) {
    for (j in mech_names) {
      v <- s$scores[[dname]][, j]
      sum_rows[[length(sum_rows) + 1]] <- data.table(
        cohort = s$cohort, patient = s$patient, section = s$section,
        d = as.integer(dname), mechanism = j, n_spots = length(v),
        mean = mean(v), sd = sd(v)
      )
    }
  }
}
fwrite(rbindlist(sum_rows),
       file.path(ROOT, "06_discovery_spatial_reproducibility", "mechanism_score_section_summary.tsv"), sep = "\t")
log_msg("COMPLETE 05: scores for", length(score_store), "sections; mechanisms:", paste(mech_names, collapse = ","))