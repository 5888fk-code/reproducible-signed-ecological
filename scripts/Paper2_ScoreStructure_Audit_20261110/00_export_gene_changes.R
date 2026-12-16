if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
root <- "Paper2_ScoreStructure_Audit_20261110"
input <- file.path(root, "inputs")
dir.create(input, recursive=TRUE, showWarnings=FALSE)
old <- "Paper2_CARE_Validation_20261110"
frozen <- "GBM_Paper2_BiologicalDirections_Trajectory_MRI"
read_tsv <- function(f) read.delim(f, check.names=FALSE, stringsAsFactors=FALSE)
write_tsv <- function(x, f) write.table(x, file.path(input,f), sep="\t", quote=FALSE, row.names=FALSE)
pair <- read_tsv(file.path(old,"results/preflight/pair_and_barcode_audit.tsv"))
pair <- pair[pair$include_all_first, ]
stopifnot(nrow(pair)==52L, sum(pair$include_no_known_GLASS_overlap)==42L, !anyDuplicated(pair$patient_id))
original <- read_tsv(file.path(old,"results/raw_bridge_first_recurrence/all_first_recurrences/patient_deltas.tsv"))
stopifnot(identical(pair$patient_id, original$patient_id), identical(pair$center, original$center))
programs <- c("VASCULAR","HYPOXIA","IMMUNE","ECM","NEURAL","REACTIVE")
A <- readRDS(file.path(frozen,"02_freeze/anchored_mechanism_directions.rds"))[["8"]]
stopifnot(identical(colnames(A), programs))
cal <- read_tsv(file.path(old,"results/raw_bridge_first_recurrence/calibration.tsv"))
stopifnot(identical(rownames(A),cal$gene))
cal <- cal[cal$effective, ]
genes <- cal$gene
stopifnot(length(genes)==200L)
B <- sweep(A[genes, ,drop=FALSE], 2L, colSums(abs(A[genes, ,drop=FALSE])), "/")
pb <- readRDS("../input_resources/care_bulk/data/CARE_GSE274546/CARE_pseudobulk.rds")$pb
samples <- c(pair$primary_gsm, pair$recurrent_gsm)
stopifnot(all(samples %in% colnames(pb)), all(genes %in% rownames(pb)))
counts <- pb[,samples,drop=FALSE]
log_cpm <- log2(sweep(counts[genes,,drop=FALSE], 2L, colSums(counts), "/") * 1e6 + 1)
pri <- seq_len(nrow(pair)); rec <- pri+nrow(pair)
delta <- t(sweep(log_cpm[,rec]-log_cpm[,pri], 1L, cal$scale, "/"))
scores <- delta %*% B
error <- max(abs(scores-as.matrix(original[,programs])))
stopifnot(error < 1e-11, all(is.finite(delta)))
primary42 <- pri[pair$include_no_known_GLASS_overlap]
write_tsv(data.frame(patient_id=pair$patient_id,center=pair$center,
                     primary_sample=pair$primary_gsm,recurrent_sample=pair$recurrent_gsm,
                     primary42=pair$include_no_known_GLASS_overlap),"patients.tsv")
write_tsv(data.frame(gene=genes,B,check.names=FALSE),"normalized_weights.tsv")
write_tsv(data.frame(patient_id=pair$patient_id,delta,check.names=FALSE),"gene_changes.tsv")
write_tsv(data.frame(gene=genes,primary_mean_logcpm=rowMeans(log_cpm[,primary42,drop=FALSE]),
                     primary_median=cal$primary_median,primary_scale=cal$scale),"gene_features.tsv")
write_tsv(data.frame(gene=genes,log_cpm,check.names=FALSE),"logcpm_selected_genes.tsv")
write_tsv(original,"archived_scores.tsv")
write_tsv(data.frame(max_score_reconstruction_error=error,effective_genes=length(genes),
                     all_pairs=nrow(pair),primary_pairs=length(primary42)),"EXPORT_CHECK.tsv")
capture.output(sessionInfo(),file=file.path(root,"R_EXPORT_SESSION.txt"))
print(data.frame(max_score_reconstruction_error=error,effective_genes=length(genes)))
