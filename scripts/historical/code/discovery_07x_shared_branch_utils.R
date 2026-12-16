# 07x_shared_branch_utils.R
# Shared helpers for the 07C-07J continuation branch:
# audit logging, patient-section expression loader, per-patient correlation.

# ---- Audit log ----
branch_log_path <- file.path(RESULTS_DIR, "07j_model_selection", "analysis_branch_log.tsv")
branch_log_init <- function() {
  if (!file.exists(branch_log_path)) {
    dt <- data.table(timestamp = character(), step = character(), decision = character(),
                     reason = character(), input_hash = character(), output_hash = character(),
                     status = character())
    fwrite(dt, branch_log_path, sep = "\t")
  }
  invisible(TRUE)
}
branch_log <- function(step, decision, reason = "", input_hash = "", output_hash = "", status = "OK") {
  dt <- data.table(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    step = step, decision = decision, reason = reason,
    input_hash = input_hash, output_hash = output_hash, status = status
  )
  fwrite(dt, branch_log_path, sep = "\t", append = TRUE)
  log_msg("[branch]", step, "|", decision, "|", reason)
}

# ---- Load QC-passed sections ----
load_qc_sections <- function(eligible_genes = NULL) {
  qc_pass <- fread(file.path(DATA_DIR, "processed", "qc_passed_sections.csv"))
  secs <- list()
  for (sk in qc_pass$section_key) {
    s <- readRDS(file.path(DATA_DIR, "processed", paste0("section_", gsub("[^A-Za-z0-9_.-]","_", sk), ".rds")))
    coords <- s$coords
    if ("in_tissue" %in% names(coords)) coords <- coords[coords$in_tissue == 1, , drop = FALSE]
    spots <- intersect(colnames(s$mat), coords$barcode)
    if (length(spots) < cfg$section_min_spots) next
    xy <- as.matrix(coords[match(spots, coords$barcode), c("pxl_row", "pxl_col"), with = FALSE])
    g <- if (is.null(eligible_genes)) rownames(s$mat) else intersect(eligible_genes, rownames(s$mat))
    secs[[sk]] <- list(
      cohort = s$cohort, patient = s$patient, section = s$section,
      mat = s$mat[g, spots, drop = FALSE], xy = xy,
      coords = coords[match(spots, coords$barcode)]
    )
  }

  # Some internal records are byte-identical copies of public sections. They
  # must not receive extra weight inside a patient's Fisher-z average. Detect
  # exact expression-matrix duplicates within patient and retain the public
  # record when a public/internal pair exists.
  sec_index <- rbindlist(lapply(names(secs), function(sk) {
    s <- secs[[sk]]
    data.table(
      section_key = sk,
      patient = s$patient,
      cohort = s$cohort,
      section = s$section,
      matrix_sha256 = digest::digest(s$mat, algo = "sha256", serialize = TRUE)
    )
  }))
  sec_index[, internal_record := cohort == "internal_discovery"]
  setorder(sec_index, patient, matrix_sha256, internal_record, section_key)
  sec_index[, keep := seq_len(.N) == 1L, by = .(patient, matrix_sha256)]
  dup_groups <- sec_index[, .N, by = .(patient, matrix_sha256)][N > 1L]
  dup_audit <- sec_index[dup_groups, on = .(patient, matrix_sha256), nomatch = 0L]
  dup_audit[, retained_section_key := section_key[keep][1L],
            by = .(patient, matrix_sha256)]
  # The authoritative input-level audit is written by Step 03. Keep this
  # downstream defensive check separate so a clean 41-section input cannot
  # overwrite the original kept/dropped duplicate record with an empty table.
  dup_out <- file.path(RESULTS_DIR, "01_qc", "downstream_duplicate_guard_audit.tsv")
  dir.create(dirname(dup_out), recursive = TRUE, showWarnings = FALSE)
  fwrite(dup_audit, dup_out, sep = "\t")
  secs[sec_index[keep == TRUE]$section_key]
}

# ---- Per-section z-scored expression (within section) ----
section_zmat <- function(sec) {
  z <- t(scale(t(as.matrix(sec$mat))))
  z[!is.finite(z)] <- 0
  z
}

# ---- Per-section Spearman matrix on z (rank-based) ----
section_cor_rank <- function(sec) {
  z <- section_zmat(sec)
  mr <- t(apply(z, 1, rank, na.last = "keep", ties.method = "average"))
  cor(t(mr), use = "pairwise.complete.obs")
}

# ---- Per-patient correlation matrix (section -> patient, equal weight) ----
# NA-tolerant: sum Fisher-z over sections where the pair is finite, divide by
# the number of finite contributions, so pairs measured in fewer sections or
# patients remain defined rather than propagating NA.
patient_cor_matrix <- function(secs, patient, gene_order) {
  secs_p <- secs[vapply(secs, function(s) s$patient == patient, logical(1))]
  if (length(secs_p) == 0) return(NULL)
  zacc <- matrix(0, length(gene_order), length(gene_order),
                 dimnames = list(gene_order, gene_order))
  cnt <- matrix(0, length(gene_order), length(gene_order),
                dimnames = list(gene_order, gene_order))
  for (sec in secs_p) {
    cm <- section_cor_rank(sec)
    g <- rownames(cm)
    z <- fisher_z(cm, cfg$moran_fisher_z_clamp)
    ok <- is.finite(z)
    z_sub <- zacc[g, g]; c_sub <- cnt[g, g]
    z_sub[ok] <- z_sub[ok] + z[ok]
    c_sub[ok] <- c_sub[ok] + 1
    zacc[g, g] <- z_sub
    cnt[g, g] <- c_sub
  }
  tanh(zacc / pmax(cnt, 1))
}

# ---- Patient-bootstrap meta correlation (NA-tolerant, equal patient weight) ----
meta_cor_from_patient_matrices <- function(patient_mats, gene_order) {
  n <- length(gene_order)
  acc <- matrix(0, n, n, dimnames = list(gene_order, gene_order))
  cnt <- matrix(0, n, n)
  for (pm in patient_mats) {
    z <- fisher_z(pm, cfg$moran_fisher_z_clamp)
    ok <- is.finite(z)
    acc[ok] <- acc[ok] + z[ok]
    cnt[ok] <- cnt[ok] + 1
  }
  tanh(acc / pmax(cnt, 1))
}
