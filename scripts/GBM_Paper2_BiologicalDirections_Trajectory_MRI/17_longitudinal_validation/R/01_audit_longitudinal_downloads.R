# 01_audit_longitudinal_downloads.R - verify downloaded files against download manifest
source("R/longitudinal_utils.R")
log_msg("START 01 audit longitudinal downloads")

man <- fread(file.path(LV, "08_checksums", "all_downloaded_files_sha256.tsv"), sep = "\t")
base_by_dataset <- c(
  GSE254145 = "03_GSE254145_spatial_discovery",
  GSE174554 = "04_GSE174554_external",
  GSE339484 = "05_GSE339484_bulk_validation",
  GLASS = "06_GLASS_bulk_validation",
  GSE254875 = "07_GSE254875_superseries_metadata"
)
audit_rows <- list()
for (i in seq_len(nrow(man))) {
  r <- man[i]
  base <- base_by_dataset[[r$dataset]]
  cand <- file.path(LV, base, r$filename)
  if (!file.exists(cand)) {
    all_files <- list.files(file.path(LV, base), recursive = TRUE, full.names = TRUE)
    cand <- all_files[basename(all_files) == r$filename][1]
  }
  cand <- cand[1]
  ok <- FALSE
  if (!is.na(cand) && file.exists(cand)) {
    h <- sha256_file(cand)
    ok <- identical(h, r$sha256)
  }
  audit_rows[[i]] <- data.table(
    dataset = r$dataset, filename = r$filename,
    bytes_expected = r$bytes, bytes_on_disk = if (!is.na(cand) && file.exists(cand)) file.size(cand) else NA_integer_,
    hash_match = ok, status = r$status
  )
}
audit_tab <- rbindlist(audit_rows)
fwrite(audit_tab, file.path(LV, "02_manifests", "download_audit_results.tsv"), sep = "\t")
n_bad <- sum(!audit_tab$hash_match, na.rm = TRUE)
log_msg("audit: ", nrow(audit_tab), " files; hash mismatches: ", n_bad)
if (n_bad > 0) {
  print(audit_tab[hash_match == FALSE])
  stop("HARD STOP: downloaded-file hash mismatch")
}
audit_log("01_audit_longitudinal_downloads", "ALL", "audit", n_patients = nrow(audit_tab), status = "PASS")