# 02_verify_paper1_backbone.R - Phase 0: verify paper1 freeze hashes + reproduce U + eig9
source("R/00_shared.R")
log_msg("START 02 verify paper1 backbone")

freeze_dir <- file.path(ROOT, "data", "03_backbone")
hash_ref <- fread(file.path(freeze_dir, "discovery_freeze_sha256.tsv"))

# ---- verify required backbone hashes against the paper1 approved archive ----
required <- c(
  "F0_frozen_loadings.tsv", "discovery_q99_subspace_projector.rds",
  "eligible_genes_200.tsv", "discovery_preprocessing_manifest.yml",
  "discovery_residualization_manifest.yml", "discovery_spatial_graph_manifest.yml",
  "discovery_subspace_definition.yml", "discovery_q99_residual_eigenvalues.tsv",
  "discovery_q99_subspace_U.rds", "discovery_q99_subspace_U.tsv"
)
verify_rows <- list()
for (f in required) {
  fp <- file.path(freeze_dir, f)
  obs <- sha256_file(fp)
  ref <- hash_ref[file == f]$sha256
  ok <- length(ref) == 1 && identical(obs, ref)
  verify_rows[[length(verify_rows) + 1]] <- data.table(
    file = f, observed_sha256 = obs, reference_sha256 = if (length(ref)) ref else NA_character_,
    match = ok
  )
  if (!ok) stop("HARD STOP: paper1 backbone hash mismatch for ", f)
}
verify_tab <- rbindlist(verify_rows)
fwrite(verify_tab, file.path(ROOT, "03_paper1_backbone", "backbone_hash_verification.tsv"), sep = "\t")
log_msg("all required backbone hashes MATCH the approved paper1 archive")

# ---- reproduce U from discovery residual meta-correlation C_D ----
sc <- readRDS(file.path(ROOT, "data", "04_meta", "scoring_12c.rds"))
C_D <- sc$meta_res
gene_order <- sc$gene_order
stopifnot(identical(gene_order, fread(file.path(freeze_dir, "eligible_genes_200.tsv"))$gene))
ev <- eigen(C_D, symmetric = TRUE)
U_recomputed <- ev$vectors[, seq_len(cfg$d_primary), drop = FALSE]
rownames(U_recomputed) <- gene_order
U_frozen <- readRDS(file.path(freeze_dir, "discovery_q99_subspace_U.rds"))
stopifnot(identical(rownames(U_frozen), gene_order))
align_cor <- sapply(seq_len(cfg$d_primary), function(k)
  abs(cor(U_recomputed[, k], U_frozen[, k])))
cat("per-column |cor| recomputed vs frozen U:", paste(round(align_cor, 6), collapse = ", "), "\n")
stopifnot(all(align_cor > 0.999999))
# sign-align and max abs diff
sgn <- sign(colSums(U_recomputed * U_frozen))
maxdiff <- max(abs(U_recomputed * matrix(sgn, nrow(U_recomputed), ncol(U_recomputed), byrow = TRUE) - U_frozen))
cat("max abs diff after sign align:", maxdiff, "\n")
stopifnot(maxdiff < 1e-10)

# ---- eig9 for d=9 sensitivity (same C_D eigendecomposition) ----
eig9 <- ev$vectors[, 9]
names(eig9) <- gene_order
saveRDS(list(C_D = C_D, gene_order = gene_order, eig9 = eig9,
             U_frozen = U_frozen, eig_values = ev$values),
        file.path(ROOT, "03_paper1_backbone", "backbone_reproduction.rds"))
log_msg("backbone reproduction verified; eig9 extracted for d=9 sensitivity (lambda9=", round(ev$values[9], 4), ")")

writeLines(paste0("PAPER1_BACKBONE_LOCKED ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(ROOT, "02_freeze", "PAPER1_BACKBONE_LOCKED.flag"))
log_msg("COMPLETE 02")
