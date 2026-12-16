if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
}
out <- "Paper2_CARE_Validation_20261110"
result <- file.path(out, "results", "preflight")
dir.create(result, recursive = TRUE, showWarnings = FALSE)
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, name) {
  write.table(x, file.path(result, name), sep = "\t", row.names = FALSE, quote = FALSE)
}

archive <- "../input_resources/care_metadata"
audit_base <- "../input_resources/care_cell_qc"
checkpoints <- file.path(audit_base, "07_audit/sample_checkpoints")
code_md5 <- unname(tools::md5sum(file.path(audit_base, "06_code/aggregate_cells.R")))
config_md5 <- unname(tools::md5sum(file.path(audit_base, "00_protocol/run_config.json")))
crosswalk <- read_tsv(file.path(archive, "CARE_GLASS_canonical_patient_overlap.tsv"))
linker <- read_tsv(file.path(out, "inputs/care_wt_synapse_dna_snrna_id_linker.txt"))
glass <- read_tsv(paste0("GBM_Paper2_BiologicalDirections_Trajectory_MRI/17_longitudinal_validation/",
                         "14_validation_C_GLASS/GLASS_eligible_pairs.tsv"))
pairs <- read_tsv("../input_resources/care_bulk/tables/E0_SAMPLE_PAIR_AUDIT.tsv")
pairs <- pairs[pairs$include, ]
pair_gsm <- c(pairs$primary_sample_id, pairs$recurrent_sample_id)
stopifnot(nrow(glass) == 115L, nrow(pairs) == 59L, !anyDuplicated(pair_gsm),
          !anyDuplicated(crosswalk$gsm), !anyDuplicated(linker$ID))
samples <- crosswalk[match(pair_gsm, crosswalk$gsm), ]
published <- read_tsv(file.path(out, "inputs/CARE_author_sample_table.tsv"))
stopifnot(!anyDuplicated(published$sample_id))
clinical <- published[match(samples$sample_id, published$sample_id), ]
surgery <- trimws(clinical$surgery)
ordinal <- as.integer(sub("^([0-9]+).*", "\\1", sub("^Primary$", "0", surgery)))
stopifnot(identical(samples$sample_id, clinical$sample_id), all(clinical$platform_10x == "Yes"),
          all(clinical$idh == "IDHwt"), identical(ordinal, samples$recurrence_ordinal))
linked <- linker[match(samples$sample_id, linker$ID), ]
has_link <- !is.na(linked$ID)
stopifnot(identical(samples$gsm, pair_gsm),
          identical(samples$sample_id[has_link], linked$ID[has_link]),
          identical(samples$aliquot_barcode[has_link], linked$aliquot_barcode[has_link]),
          all(samples$aliquot_barcode[!has_link] == ""))
glass_case <- rep("", nrow(samples))
is_glass <- has_link & startsWith(linked$aliquot_barcode, "GLSS-")
glass_case[is_glass] <- sub("^(GLSS-[^-]+-[^-]+)-.*$", "\\1", linked$aliquot_barcode[is_glass])
stopifnot(identical(glass_case, samples$canonical_GLASS_patient))

map <- c(Malignant = "malignant", TAM = "myeloid", Lymphocyte = "lymphoid",
         `Excitatory neuron` = "neural_glial", `Inhibitory neuron` = "neural_glial",
         Oligodendrocyte = "neural_glial", OPC = "neural_glial", Astrocyte = "neural_glial",
         Endothel = "vascular_stromal", Pericyte = "vascular_stromal", Other = "other")
write_tsv(data.frame(author_label = names(map), lineage = unname(map)), "lineage_map.tsv")
classes <- unique(unname(map))
meta <- readRDS(file.path(out, "inputs/celltype_meta_data_2025_01_08.RDS"))
stopifnot(!anyDuplicated(meta[c("ID", "CellID")]), all(meta$CellType %in% names(map)))
meta_by_id <- split(meta, meta$ID)
raw <- file.path("../input_resources/care_counts", samples$archive_member)
stopifnot(all(file.exists(raw)), all(file.size(raw) == samples$bytes))

# The archived aggregation matched every QC ID directly against count-matrix
# columns, and compared each matched column total with the author's UMI total.
check_sample <- function(i) {
  id <- samples$sample_id[i]
  md <- meta_by_id[[id]]
  prefix <- file.path(checkpoints, id)
  done <- read_tsv(paste0(prefix, "_done.tsv"))
  cells <- read_tsv(paste0(prefix, "_key_cell_scores.tsv.gz"))
  m <- match(md$CellID, cells$CellID)
  stopifnot(nrow(done) == 1L, done$sample_id == id, done$code_md5 == code_md5,
            done$config_md5 == config_md5, done$n_QC_cells == nrow(cells),
            all(cells$ID == id), !anyDuplicated(cells$CellID),
            all(md$Sample[!is.na(m)] == cells$Library[m[!is.na(m)]]),
            all(md$CellType[!is.na(m)] == cells$author_cell_type[m[!is.na(m)]]),
            done$max_author_library_difference == 0,
            done$n_raw_cells == c(pairs$n_nuclei_primary, pairs$n_nuclei_recurrent)[i])
  counts <- table(factor(unname(map[as.character(md$CellType[!is.na(m)])]), levels = classes))
  stopifnot(sum(counts) == sum(!is.na(m)), unname(counts["malignant"]) == done$n_malignant)
  cbind(data.frame(gsm = samples$gsm[i], sample_id = id, source = samples$source[i],
                   stage = samples$stage[i], recurrence_ordinal = samples$recurrence_ordinal[i],
                   expected_author_QC = nrow(md), matched = sum(!is.na(m)),
                   match_rate = mean(!is.na(m)), raw_nuclei = done$n_raw_cells,
                   matched_fraction_of_raw = sum(!is.na(m)) / done$n_raw_cells,
                   max_author_UMI_difference = done$max_author_library_difference,
                   checkpoint_source_md5 = done$source_md5,
                   raw_archive_member = samples$archive_member[i]),
        as.data.frame(as.list(setNames(as.integer(counts), classes))))
}
sample_audit <- do.call(rbind, lapply(seq_len(nrow(samples)), check_sample))
write_tsv(sample_audit, "sample_barcode_and_lineage_audit.tsv")

pri <- seq_len(nrow(pairs))
rec <- pri + nrow(pairs)
patient_key <- paste0("CARE::", sub("^P", "", pairs$patient_id))
stopifnot(identical(samples$patient_id[pri], patient_key),
          identical(samples$patient_id[rec], patient_key),
          identical(clinical$patient_id[pri], pairs$patient_id),
          identical(clinical$patient_id[rec], pairs$patient_id),
          all(samples$source[pri] == samples$source[rec]))
both_linked <- has_link[pri] & has_link[rec]
stopifnot(all(glass_case[pri[both_linked]] == glass_case[rec[both_linked]]))
pair_glass_case <- ifelse(nzchar(glass_case[pri]), glass_case[pri], glass_case[rec])
audit <- data.frame(patient_id = pairs$patient_id,
                    primary_gsm = pair_gsm[pri], recurrent_gsm = pair_gsm[rec],
                    T1 = samples$sample_id[pri], T2 = samples$sample_id[rec],
                    center = samples$source[pri], stage_T1 = samples$stage[pri],
                    stage_T2 = samples$stage[rec], ordinal_T2 = samples$recurrence_ordinal[rec],
                    T1_match_rate = sample_audit$match_rate[pri],
                    T2_match_rate = sample_audit$match_rate[rec],
                    linker_T1_present = has_link[pri], linker_T2_present = has_link[rec],
                    glass_case = pair_glass_case,
                    paper2_glass_overlap = pair_glass_case %in% glass$case_barcode)
audit$first_recurrence <- with(audit, stage_T1 == "primary" & stage_T2 == "recurrent" & ordinal_T2 == 1L)
audit$barcode_pass <- with(audit, T1_match_rate >= .95 & T2_match_rate >= .95)
audit$include_all_first <- audit$first_recurrence & audit$barcode_pass
audit$include_no_known_GLASS_overlap <- audit$include_all_first & !audit$paper2_glass_overlap
audit$exclusion_reason_independent <- ifelse(!audit$first_recurrence, "not_primary_to_first_recurrence",
                                      ifelse(!audit$barcode_pass, "barcode_gate_failed",
                                      ifelse(audit$paper2_glass_overlap, "known_Paper2_GLASS_overlap", "")))
write_tsv(audit, "pair_and_barcode_audit.tsv")
stopifnot(sum(audit$include_all_first) == 52L, sum(audit$include_no_known_GLASS_overlap) == 42L)

support <- function(eligible, cohort) {
  lineages <- setdiff(classes, "other")
  a <- sample_audit[pri[eligible], lineages, drop = FALSE]
  b <- sample_audit[rec[eligible], lineages, drop = FALSE]
  paired_support <- a >= 25L & b >= 25L
  core <- colMeans(paired_support) >= .80
  individual <- rowSums(paired_support[, core, drop = FALSE]) == sum(core) &
    rowSums(a[, core, drop = FALSE]) / sample_audit$expected_author_QC[pri[eligible]] >= .80 &
    rowSums(b[, core, drop = FALSE]) / sample_audit$expected_author_QC[rec[eligible]] >= .80
  data.frame(cohort, lineage = lineages, pairs = sum(eligible),
             pairs_at_least_25_each_stage = colSums(paired_support), support = colMeans(paired_support),
             core, n_core = sum(core), pairs_covering_current_cores = sum(individual),
             composition_gate = sum(core) >= 3L && all(core[c("malignant", "myeloid")]) && sum(individual) >= 30L,
             row.names = NULL)
}
lineage <- rbind(support(audit$include_all_first, "all_first_recurrences"),
                 support(audit$include_no_known_GLASS_overlap, "no_known_GLASS_overlap"))
write_tsv(lineage, "lineage_support.tsv")
print(lineage, row.names = FALSE)
cat("Barcode audit:", sum(sample_audit$matched), "/", sum(sample_audit$expected_author_QC), "nuclei\n")
