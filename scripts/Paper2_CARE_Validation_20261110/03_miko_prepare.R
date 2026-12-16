if (.Platform$OS.type == "windows") {
  invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
}
suppressPackageStartupMessages(library(Matrix))
project <- "Paper2_CARE_Validation_20261110"
result <- file.path(project, "results/miko_pilot")
dir.create(result, recursive = TRUE, showWarnings = FALSE)
source <- "../input_resources/lineage_validation"
frozen <- "GBM_Paper2_BiologicalDirections_Trajectory_MRI"
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(data, name) {
  write.table(data, file.path(result, name), sep = "\t", row.names = FALSE, quote = FALSE)
}

map <- c(tumor = "malignant", myeloid = "myeloid", lymphoid = "lymphoid",
         astrocyte = "neural_glial", neuron = "neural_glial", oligodendrocyte = "neural_glial",
         endothelial = "vascular_stromal", pericyte = "vascular_stromal", other = "other")
write_tsv(data.frame(author_label = names(map), lineage = unname(map)), "lineage_map.tsv")
classes <- unique(unname(map))
meta <- read.csv(file.path(source, "downloads/meta_data_mikolajewicz_cohort_2800524.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
names(meta)[1L] <- "cell_id"
pairs <- read_tsv(file.path(source, "metadata/MIKO_LONGITUDINAL_PAIR_MAP.tsv"))
stopifnot(!anyDuplicated(meta$cell_id), all(meta$cell_type %in% names(map)), !anyDuplicated(pairs$patient_id))
pairs <- pairs[tolower(pairs$eligible_GBM) == "true", c("patient_id", "primary", "recurrence", "idh_status")]
samples <- c(pairs$primary, pairs$recurrence)
stopifnot(nrow(pairs) == 5L, !anyDuplicated(samples), all(pairs$idh_status == "wt"))
stopifnot(all(meta$primary_recurrent_status[meta$sample %in% pairs$primary] == "P"),
          all(meta$primary_recurrent_status[meta$sample %in% pairs$recurrence] == "R"),
          all(meta$idh_status[meta$sample %in% samples] == "wt"))
meta$lineage <- unname(map[meta$cell_type])
sizes <- with(meta, table(factor(sample, levels = samples), factor(lineage, levels = classes)))
dimnames(sizes) <- list(samples, classes)
stopifnot(all(rowSums(sizes) > 0))

support <- function(minimum) {
  named <- setdiff(classes, "other")
  paired <- sizes[pairs$primary, named, drop = FALSE] >= minimum &
    sizes[pairs$recurrence, named, drop = FALSE] >= minimum
  cores <- named[colMeans(paired) >= .80]
  coverage <- rowSums(sizes[, cores, drop = FALSE]) / rowSums(sizes)
  eligible <- rowSums(paired[, cores, drop = FALSE]) == length(cores) &
    coverage[pairs$primary] >= .80 & coverage[pairs$recurrence] >= .80
  list(cores = cores, coverage = coverage, eligible = eligible,
       table = data.frame(minimum_per_stage = minimum, lineage = named,
                          pairs_supporting = colSums(paired), candidate_pairs = nrow(pairs),
                          core = named %in% cores, pairs_passing_available_cores = sum(eligible),
                          composition_feasible = length(cores) >= 3L && all(c("malignant", "myeloid") %in% cores),
                          row.names = NULL))
}
gate <- support(25L)
gate50 <- support(50L)
write_tsv(rbind(gate$table, gate50$table), "lineage_support.tsv")
pairs$recurrence_ordinal <- "unverified"
pairs$core_coverage_primary <- unname(gate$coverage[pairs$primary])
pairs$core_coverage_recurrence <- unname(gate$coverage[pairs$recurrence])
pairs$passes_pilot_lineage_gate <- gate$eligible
write_tsv(pairs, "pair_eligibility.tsv")
write_tsv(data.frame(sample = samples, as.data.frame.matrix(sizes), row.names = NULL), "lineage_counts.tsv")
stopifnot(all(gate$table$composition_feasible), sum(gate$eligible) == 4L)

A <- readRDS(file.path(frozen, "02_freeze/anchored_mechanism_directions.rds"))[["8"]]
cat("RNA read starting\n"); flush.console()
obj <- readRDS(file.path(source, "downloads/seurat_object_mikolajewicz_cohort_280524.rds"))
rna <- methods::slot(obj, "assays")[["RNA"]]
if ("counts" %in% methods::slotNames(rna)) {
  counts <- methods::slot(rna, "counts")
} else {
  counts <- methods::slot(rna, "layers")[["counts"]]
}
stopifnot(inherits(counts, "dgCMatrix"), !is.null(dimnames(counts)),
          !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
stopifnot(setequal(meta$cell_id, colnames(counts)))
order <- match(colnames(counts), meta$cell_id)
obj_meta <- methods::slot(obj, "meta.data")
obj_idx <- match(meta$cell_id, rownames(obj_meta))
stopifnot(!anyNA(obj_idx), identical(as.character(obj_meta$cell_type[obj_idx]), meta$cell_type),
          identical(as.character(obj_meta$sample[obj_idx]), meta$sample),
          identical(as.character(obj_meta$primary_recurrent_status[obj_idx]), meta$primary_recurrent_status),
          identical(as.character(obj_meta$idh_status[obj_idx]), meta$idh_status))
meta <- meta[order, ]
rm(obj, obj_meta, rna)
invisible(gc())
totals <- Matrix::colSums(counts)
stopifnot(all(is.finite(totals)), all(totals > 0), all(totals == meta$nCount_RNA))
genes <- intersect(rownames(A), rownames(counts))
target <- counts[genes, , drop = FALSE]
stopifnot(all(is.finite(target@x)), all(target@x >= 0), all(target@x == trunc(target@x)))
rm(counts)
cat("RNA read and cell ID check completed\n"); flush.console()
write_tsv(data.frame(sample = samples, matched = as.integer(table(factor(meta$sample, samples))),
                     author_retained = rowSums(sizes), match_fraction = 1,
                     max_abs_library_difference = 0, row.names = NULL), "sample_barcode_audit.tsv")

profiles <- list()
for (s in samples) {
  take <- which(meta$sample == s)
  groups <- split(take, factor(meta$lineage[take], levels = classes))
  groups$all <- take
  profiles[[s]] <- lapply(groups, function(idx) {
    if (!length(idx)) return(NULL)
    m <- target[, idx, drop = FALSE]
    list(n = length(idx), umi = sum(totals[idx]),
         mean_cpm = Matrix::rowMeans(m %*% Diagonal(x = 1e6 / totals[idx])),
         sum_umi = Matrix::rowSums(m))
  })
}
saveRDS(list(profiles = profiles, pairs = pairs, cores = gate$cores), file.path(result, "linear_profiles.rds"))
profile_table <- do.call(rbind, lapply(names(profiles), function(s) {
  do.call(rbind, lapply(names(profiles[[s]]), function(lineage) {
    v <- profiles[[s]][[lineage]]
    if (is.null(v)) return(NULL)
    data.frame(sample = s, lineage, gene = names(v$mean_cpm),
                nuclei = v$n, full_library_UMI = v$umi,
                mean_per_nucleus_CPM = v$mean_cpm, sum_UMI = v$sum_umi)
  }))
}))
write_tsv(profile_table, "source_linear_profiles.tsv")
cat("Linear profile extraction complete\n")
