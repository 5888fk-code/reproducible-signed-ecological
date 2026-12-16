# 13_freeze_validation_A.R - freeze validation A result
source("R/00_shared.R")
log_msg("START 13 freeze validation A")
stopifnot(file.exists(file.path(ROOT, "09_validation_A_GSE194329", "VALIDATION_A_DECISION.tsv")))
files <- list.files(file.path(ROOT, "09_validation_A_GSE194329"), full.names = TRUE)
hash_tab <- data.table(file = basename(files), sha256 = vapply(files, sha256_file, character(1)),
                       bytes = vapply(files, file.size, numeric(1)))
fwrite(hash_tab, file.path(ROOT, "09_validation_A_GSE194329", "validation_A_sha256.tsv"), sep = "\t")
writeLines(paste0("VALIDATION_A_FROZEN ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
           file.path(ROOT, "02_freeze", "VALIDATION_A_FROZEN.flag"))
log_msg("COMPLETE 13")