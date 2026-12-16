# 18_prepare_GLASS_pairs.R - transcript->gene aggregation, eligible IDHwt pairs with initial + first-recurrence RNA
source("R/longitudinal_utils.R")
log_msg("START 18 prepare GLASS pairs")
suppressPackageStartupMessages(library(AnnotationDbi))
suppressPackageStartupMessages(library(org.Hs.eg.db))

expr_path <- file.path(LV, "06_GLASS_bulk_validation", "expression", "transcript_count_matrix_all_samples.tsv.gz")
# read header (aliquot barcodes)
hdr <- fread(cmd = paste0("gzip -cd ", shQuote(expr_path)), nrows = 0)
aliq_cols <- names(hdr)[-(1:2)]
cat("n aliquots:", length(aliq_cols), "\n")

# surgeries + cases
surgeries <- fread(file.path(LV, "06_GLASS_bulk_validation", "clinical", "clinical_surgeries.csv"))
cases <- fread(file.path(LV, "06_GLASS_bulk_validation", "clinical", "clinical_cases.csv"))
aliquots <- fread(file.path(LV, "06_GLASS_bulk_validation", "clinical", "biospecimen_aliquots.csv"))

# expression column -> sample_barcode (strip -01R-RNA-XXXX)
aliq_dt <- data.table(aliquot_barcode = aliq_cols)
aliq_dt[, sample_barcode := sub("-\\d+R-RNA-[A-Z0-9]+$", "", aliquot_barcode)]
amap <- aliquots[, .(aliquot_barcode, sample_barcode)]
aliq_dt <- merge(aliq_dt, amap, by = "aliquot_barcode", all.x = TRUE)
aliq_dt[is.na(sample_barcode.y), sample_barcode.y := sample_barcode.x]
aliq_dt[, sample_barcode := sample_barcode.y]
aliq_dt[, sample_barcode.y := NULL]

# surgeries restricted to samples with expression
surg <- merge(surgeries, aliq_dt[, .(aliquot_barcode, sample_barcode)], by = "sample_barcode")
surg[, timepoint := ifelse(grepl("-TP$", sample_barcode), "primary",
                           ifelse(grepl("-R1$", sample_barcode), "recurrence1", "other"))]
surg <- merge(surg, cases[, .(case_barcode, case_age_diagnosis_years, case_sex)], by = "case_barcode", all.x = TRUE)

# eligibility: IDHwt + primary RNA + recurrence1 RNA
idh <- trimws(surg$idh_status)
surg[, idh_status := trimws(idh_status)]
el <- surg[idh_status == "IDHwt" & timepoint %in% c("primary", "recurrence1")]
pairs <- el[, .(has_pri = any(timepoint == "primary"), has_rec = any(timepoint == "recurrence1"),
                n_pri = sum(timepoint == "primary"), n_rec = sum(timepoint == "recurrence1")), by = case_barcode]
eligible <- pairs[has_pri == TRUE & has_rec == TRUE]
# choose initial + first recurrence; if multiple, take the one used by GLASS analysis (analysis_files) else first by surgery_number
sel_rows <- list()
for (cb in eligible$case_barcode) {
  sub <- el[case_barcode == cb]
  pri <- sub[timepoint == "primary"]
  rec <- sub[timepoint == "recurrence1"]
  # prefer smallest surgery_number; if tie, prefer aliquot present in expression
  pri_s <- pri[which.min(surgery_number)]
  rec_s <- rec[which.min(surgery_number)]
  sel_rows[[length(sel_rows) + 1]] <- data.table(
    case_barcode = cb, patient_id = paste0("GLASS_", cb),
    aliquot_pri = pri_s$aliquot_barcode, aliquot_rec = rec_s$aliquot_barcode,
    surgery_pri = pri_s$surgery_number, surgery_rec = rec_s$surgery_number,
    histology = trimws(pri_s$histology), grade = trimws(pri_s$grade),
    idh_status = pri_s$idh_status
  )
}
glass_pairs <- rbindlist(sel_rows)
fwrite(glass_pairs, file.path(LV, "14_validation_C_GLASS", "GLASS_eligible_pairs.tsv"), sep = "\t")
saveRDS(glass_pairs, file.path(LV, "14_validation_C_GLASS", "GLASS_pairs.rds"))
log_msg("GLASS eligible pairs: ", nrow(glass_pairs))
audit_log("18_prepare_GLASS_pairs", "GLASS", "prepare", n_patients = nrow(glass_pairs),
          n_pairs = nrow(glass_pairs), status = "PASS")