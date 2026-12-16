# Verify legacy pseudobulk counts directly against archived GEO matrices.
if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
}
out <- "Paper2_CARE_Validation_20261110"
preflight <- file.path(out, "results/preflight")
samples <- read.delim(file.path(preflight, "sample_barcode_and_lineage_audit.tsv"))
pairs <- read.delim(file.path(preflight, "pair_and_barcode_audit.tsv"))
pairs <- pairs[pairs$include_no_known_GLASS_overlap, ]
pri <- match(pairs$primary_gsm, samples$gsm)
rec <- match(pairs$recurrent_gsm, samples$gsm)
size <- samples$raw_nuclei[pri] + samples$raw_nuclei[rec]
centers <- names(sort(table(pairs$center), decreasing = TRUE))[1:3]
chosen <- vapply(centers, function(center) {
  indices <- which(pairs$center == center)
  indices[which.min(size[indices])]
}, integer(1L))
samples <- samples[c(pri[chosen], rec[chosen]), ]
pb <- readRDS("../input_resources/care_bulk/data/CARE_GSE274546/CARE_pseudobulk.rds")$pb
checked <- vector("list", nrow(samples))
for (i in seq_len(nrow(samples))) {
  src <- file.path("../input_resources/care_counts", samples$raw_archive_member[i])
  # These GEO members have two gzip layers before the serialized R object.
  inner <- gzfile(src, "rb")
  connection <- gzcon(inner)
  counts <- tryCatch(readRDS(connection), finally = close(connection))
  idx <- match(rownames(pb), rownames(counts))
  stopifnot(!anyDuplicated(rownames(counts)), !anyNA(idx), nrow(pb) == nrow(counts),
            ncol(counts) == samples$raw_nuclei[i])
  gap <- max(abs(Matrix::rowSums(counts)[idx] - pb[, samples$gsm[i]]))
  stopifnot(gap == 0)
  checked[[i]] <- data.frame(gsm = samples$gsm[i], sample_id = samples$sample_id[i],
                             center = samples$source[i], stage = samples$stage[i],
                             genes = nrow(counts), nuclei = ncol(counts),
                             raw_gene_order_identical = identical(rownames(pb), rownames(counts)),
                             max_difference_raw_vs_cached_UMI = gap)
  cat(samples$gsm[i], "checked\n")
  rm(counts)
  invisible(gc())
}
write.table(do.call(rbind, checked), file.path(preflight, "raw_pseudobulk_spotcheck.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
