args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
data_dir <- args[[1L]]
output <- args[[2L]]
read_matrix <- function(leaf) {
  mat <- as.matrix(read.delim(file.path(data_dir, leaf), row.names = 1L, check.names = FALSE))
  stopifnot(identical(dim(mat), c(6L, 6L)), identical(rownames(mat), colnames(mat)),
            all(is.finite(mat)), isSymmetric(unname(mat)))
  mat
}
programs <- c("VASCULAR", "HYPOXIA", "IMMUNE", "ECM", "NEURAL", "REACTIVE")
disc <- read_matrix("consensus_coupling_matrix.tsv")
oct <- read_matrix("validation_matrix_GSE318562_OCT.tsv")
stopifnot(identical(colnames(disc), programs), identical(colnames(oct), programs))
upper <- upper.tri(disc)
reference <- disc[upper]
similarity <- function(m) cor(m[upper], reference, method = "spearman")
observed <- similarity(oct)
# The original B2 loop permutes both axes in each patient matrix, then
# takes an elementwise median. A common label permutation commutes with
# the elementwise median, so the frozen consensus suffices for this replay.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(2026082407L)
draws <- lapply(seq_len(1000L), function(i) {
  perm <- sample(programs)
  data.frame(replicate=i, permutation=paste(perm, collapse="|"),
             null_similarity=similarity(oct[perm, perm, drop=FALSE]))
})
result <- do.call(rbind, draws)
q <- quantile(result$null_similarity, c(.95,.99), names=FALSE)
hits <- sum(result$null_similarity >= observed)
actual <- c(observed, q, (1 + hits) / (nrow(result) + 1))
archived <- read.delim(file.path(data_dir,"B2_coupling_similarity_null.tsv"))
stopifnot(isTRUE(all.equal(actual, as.numeric(archived[1,]), tolerance=1e-12)), hits == 0L)
write.table(result, output, row.names=FALSE, quote=FALSE, sep="\t")
cat(sprintf("PASS n=%d, observed=%.15f, q95=%.15f, q99=%.15f, hits=%d, P=%.15f\n",
            nrow(result), actual[1],actual[2],actual[3],hits,actual[4]))

