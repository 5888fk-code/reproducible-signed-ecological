# 15_freeze_OCT_primary.R - freeze OCT primary result before FFPE unlock
source("R/00_shared.R")
log_msg("START 15 freeze OCT primary")
stopifnot(file.exists(file.path(ROOT, "10_validation_B_GSE318562", "OCT_VALIDATION_DECISION.tsv")))
files <- list.files(file.path(ROOT, "10_validation_B_GSE318562"), full.names = TRUE)
hash_tab <- data.table(file = basename(files), sha256 = vapply(files, sha256_file, character(1)),
                       bytes = vapply(files, file.size, numeric(1)))
fwrite(hash_tab, file.path(ROOT, "10_validation_B_GSE318562", "OCT_primary_sha256.tsv"), sep = "\t")
writeLines(paste0("OCT_PRIMARY_FROZEN ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(ROOT, "02_freeze", "OCT_PRIMARY_FROZEN.flag"))
log_msg("COMPLETE 15")