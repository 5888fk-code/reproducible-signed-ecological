# 00_verify_frozen_inputs.R - verify all frozen Paper2 objects before any longitudinal expression access
source("R/longitudinal_utils.R")
log_msg("START 00 verify frozen inputs")

# ---- locate frozen objects ----
frozen_objs <- c(
  "02_freeze/mechanism_direction_gene_sets.tsv",
  "02_freeze/mechanism_direction_weights.tsv",
  "02_freeze/mechanism_direction_vectors.rds",
  "02_freeze/anchored_mechanism_directions.rds",
  "02_freeze/historical_SM2_SM5_exemplars.tsv",
  "02_freeze/PAPER1_BACKBONE_LOCKED.flag",
  "02_freeze/PAPER2_DISCOVERY_COMPLETE.flag",
  "02_freeze/MECHANISM_DIRECTIONS_LOCKED.flag",
  "07_discovery_coupling_geometry/consensus_coupling_matrix.tsv",
  "07_discovery_coupling_geometry/coupling_sign_consistency.tsv",
  "16_report/BIOLOGY_PRIMARY_DECISION.tsv",
  "16_report/FINAL_CLAIM_MATRIX.tsv",
  "data/03_backbone/F0_frozen_loadings.tsv",
  "data/03_backbone/eligible_genes_200.tsv",
  "data/03_backbone/discovery_q99_subspace_U.rds",
  "data/03_backbone/discovery_q99_residual_eigenvalues.tsv"
)
missing <- frozen_objs[!file.exists(file.path(P2, frozen_objs))]
if (length(missing) > 0) stop("FROZEN_PAPER2_OBJECT_AMBIGUOUS: missing ", paste(missing, collapse = "; "))

rows <- list()
for (rel in frozen_objs) {
  fp <- file.path(P2, rel)
  rows[[length(rows) + 1]] <- data.table(
    object = rel, exists = TRUE, bytes = file.size(fp),
    sha256 = if (grepl("\\.flag$", rel)) "flag_file" else sha256_file(fp)
  )
}
hash_tab <- rbindlist(rows)
fwrite(hash_tab, file.path(LV, "00_config", "FROZEN_INPUT_HASHES.tsv"), sep = "\t")

# ---- verify mechanism definitions recoverable ----
a <- load_frozen_directions()
stopifnot(identical(colnames(a$d8), mech_names))
stopifnot(ncol(a$d8) == 6, ncol(a$d7) == 6, ncol(a$d9) == 6)
stopifnot(identical(rownames(a$d8), a$genes), length(a$genes) == 201)
gs <- load_frozen_gene_sets()
stopifnot(all(mech_names %in% names(gs)))

# ---- verify coupling matrix W ----
W <- load_frozen_coupling()
stopifnot(identical(rownames(W), mech_names), identical(colnames(W), mech_names))

# ---- verify B1/B2/B3/B4 status files ----
bio <- fread(file.path(P2, "16_report", "BIOLOGY_PRIMARY_DECISION.tsv"))
stopifnot(identical(bio$biology_primary_outcome, "BIOLOGY_STRUCTURED_SPACE"))
claims <- fread(file.path(P2, "16_report", "FINAL_CLAIM_MATRIX.tsv"))
b4 <- claims[claim == "B4_TRAJECTORY_CONSISTENT_PARTIAL_ORDER"]$status
if (!grepl("NOT_SUPPORTED", b4)) stop("B4 status must remain NOT_SUPPORTED")
log_msg("frozen inputs verified: mechanisms, d=7/8/9 directions, W, B1-B4 status; hashes in 00_config/FROZEN_INPUT_HASHES.tsv")
audit_log("00_verify_frozen_inputs", "ALL", "freeze_check", status = "PASS",
          notes = paste0("frozen objects=", nrow(hash_tab), "; B4=", b4))