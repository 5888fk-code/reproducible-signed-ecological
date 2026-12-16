# 02_build_metadata_manifests.R - metadata-only manifests: samples, timepoints, pairing
source("R/longitudinal_utils.R")
log_msg("START 02 metadata manifests")

# ============ GSE254145 ============
g254 <- file.path(LV, "03_GSE254145_spatial_discovery", "raw_download")
normalized_xlsx <- file.path(g254, "GSE254145_SpatialTranscriptomics_normalized_log2_cpm.xlsx")
if (!requireNamespace("openxlsx", quietly = TRUE)) stop("Install openxlsx before running this script")
suppressPackageStartupMessages(library(openxlsx))
snames <- read.xlsx(normalized_xlsx, sheet = 1, rows = 1, cols = 1:27, colNames = FALSE)
snames <- unlist(snames, use.names = FALSE)[-1]
parse_name <- function(n) {
  parts <- strsplit(n, "_")[[1]]
  data.table(sample = n, prefix = parts[1], patient = parts[2],
             timepoint = parts[3], compartment = parts[4], probe_batch = parts[5])
}
g254_meta <- rbindlist(lapply(snames, parse_name))
g254_meta[, patient_id := paste0("G254_", patient)]
g254_meta[, paired := any(timepoint == "primary") & any(timepoint == "recurrent"), by = patient]
fwrite(g254_meta, file.path(LV, "02_manifests", "GSE254145_sample_manifest.tsv"), sep = "\t")
paired_patients <- unique(g254_meta[paired == TRUE]$patient)
log_msg("GSE254145: ", nrow(g254_meta), " AOI samples; paired patients: ",
        paste(paired_patients, collapse = ","), " (n=", length(paired_patients), ")")

# ============ GSE339484 ============
counts_path <- file.path(LV, "05_GSE339484_bulk_validation", "counts", "GSE339484_counts_All_Samples.txt.gz")
hdr <- fread(cmd = paste0("gzip -cd ", shQuote(counts_path)), nrows = 0)
cols <- names(hdr)[-1]
g339 <- data.table(sample = cols)
g339[, patient := sub("_(Primary|Recurrent)$", "", sample)]
g339[, timepoint := ifelse(grepl("_Primary$", sample), "primary", "recurrent")]
# GEO metadata from parsed sample blocks
blocks <- readLines(file.path(LV, "02_manifests", "GSE339484_geo_sample_blocks.txt"), warn = FALSE)
geo_rows <- list()
for (l in blocks) {
  ms <- gregexpr("Patient\\d+, (Grade \\d+), (IDH1 \\w+), (Primary|Recurrent)", l, perl = TRUE)[[1]]
  if (ms[1] == -1) next
  for (k in seq_along(ms)) {
    m <- regmatches(l, list(ms))[[1]][k]
    mm <- regmatches(m, regexec("Patient(\\d+), (Grade \\d+), (IDH1 \\w+), (Primary|Recurrent)", m))[[1]]
    if (length(mm) == 5) {
      geo_rows[[length(geo_rows) + 1]] <- data.table(
        patient = paste0("Patient", mm[2]),
        grade = mm[3], idh = mm[4], timepoint = tolower(mm[5])
      )
    }
  }
}
geo_meta <- rbindlist(geo_rows)
geo_meta <- unique(geo_meta)
g339 <- merge(g339, geo_meta, by = c("patient", "timepoint"), all.x = TRUE)
g339[, eligible := grade == "Grade 4" & grepl("wt", idh)]
n_pairs <- g339[, .(n = uniqueN(sample)), by = .(patient, eligible)][, .(pairs = sum(n == 2), eligible = eligible[1]), by = eligible]
fwrite(g339, file.path(LV, "02_manifests", "GSE339484_sample_manifest.tsv"), sep = "\t")
log_msg("GSE339484: ", uniqueN(g339$patient), " pairs total; eligible (IDH-wt grade-4): ",
        sum(g339$eligible[g339$timepoint == "primary"]), " patients")

# ============ GLASS ============
glass_dir <- file.path(LV, "06_GLASS_bulk_validation", "clinical")
surgeries <- fread(file.path(glass_dir, "clinical_surgeries.csv"))
cases <- fread(file.path(glass_dir, "clinical_cases.csv"))
aliquots <- fread(file.path(glass_dir, "biospecimen_aliquots.csv"))
surgeries[, histology := trimws(histology)]
surgeries[, grade := trimws(grade)]
surgeries[, idh_status := trimws(idh_status)]
# expression matrix columns (aliquot barcodes)
expr_head <- fread(cmd = paste0("gzip -cd ", shQuote(file.path(LV, "06_GLASS_bulk_validation", "expression",
                                                              "transcript_count_matrix_all_samples.tsv.gz"))), nrows = 0)
aliquot_barcodes <- names(expr_head)[-(1:2)]
# map aliquot -> sample (sample_barcode = aliquot minus -01R-RNA-XXXX suffix)
aliquot_map <- aliquots[, .(aliquot_barcode, sample_barcode)]
expr_aliq <- data.table(aliquot_barcode = aliquot_barcodes)
expr_aliq[, sample_barcode := sub("-\\d+R-RNA-[A-Z0-9]+$", "", aliquot_barcode)]
expr_aliq <- merge(expr_aliq, aliquot_map, by = "aliquot_barcode", all.x = TRUE)
if (anyNA(expr_aliq$sample_barcode.y)) expr_aliq[is.na(sample_barcode.y), sample_barcode.y := sample_barcode.x]
# surgeries: keep RNA samples that exist in expression matrix
surg <- merge(surgeries, expr_aliq[, .(sample_barcode = ifelse(is.na(sample_barcode.y), sample_barcode.x, sample_barcode.y))],
              by = "sample_barcode")
surg[, timepoint := ifelse(grepl("-TP$", sample_barcode), "primary", ifelse(grepl("-R1$", sample_barcode), "recurrence1", "other"))]
surg[, case_project := NULL]
surg <- merge(surg, cases[, .(case_barcode, case_age_diagnosis_years, case_sex)], by = "case_barcode", all.x = TRUE)
# eligible: IDHwt + RNA at primary and at first recurrence
surg_el <- surg[idh_status == "IDHwt" & timepoint %in% c("primary", "recurrence1")]
pairs <- surg_el[, .(has_pri = any(timepoint == "primary"), has_rec = any(timepoint == "recurrence1")), by = case_barcode]
eligible_cases <- pairs[has_pri == TRUE & has_rec == TRUE]$case_barcode
fwrite(surg, file.path(LV, "02_manifests", "GLASS_surgeries_with_expression.tsv"), sep = "\t")
fwrite(data.table(case_barcode = eligible_cases, role = "eligible_primary_recurrence"),
       file.path(LV, "02_manifests", "GLASS_eligible_cases.tsv"), sep = "\t")
log_msg("GLASS: ", nrow(surgeries), " surgery records; cases with RNA at both timepoints (IDHwt): ",
        length(eligible_cases))

# ============ GSE174554 (pairing unresolved at metadata level) ============
g174 <- data.table(
  dataset = "GSE174554",
  pairing_status = "PAIRING_UNRESOLVED",
  note = "GEO sample titles lack primary/recurrent annotation; per frozen rules pairing must not be inferred from expression; spatial slide prefixes: SF10592D1, SF11082_B5, SF11331B2, SF11720D2, SF11857B1, SF11873_A2, SF12407_D1, SF12754_C1, SF4297A2, SF6621A2 (10 slides); 80 snRNA GSM; 10 spatial_proteomics GSM"
)
fwrite(g174, file.path(LV, "02_manifests", "GSE174554_pairing_status.tsv"), sep = "\t")
log_msg("GSE174554: pairing UNRESOLVED from available GEO metadata (documented, not inferred)")

audit_log("02_build_metadata_manifests", "ALL", "metadata", status = "PASS",
          notes = paste0("G254145 pairs=", length(paired_patients), "; G339484 eligible=",
                         sum(g339$eligible[g339$timepoint == "primary"]), "; GLASS eligible=", length(eligible_cases)))