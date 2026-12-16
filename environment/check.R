# Parse the archived R source without executing its analyses.
paths <- list.files(c("scripts", "checks"), "[.]R$", recursive=TRUE, full.names=TRUE)
stopifnot(length(paths)>0)
for (p in paths) invisible(parse(file=p, encoding="UTF-8"))
cat("Parsed",length(paths),"R files.\n")
packages <- c("AnnotationDbi","FNN","GPArotation","MASS","Matrix","RSpectra","Rcpp",
              "Seurat","SeuratObject","data.table","digest","ggplot2","hdf5r","igraph",
              "jsonlite","openxlsx","org.Hs.eg.db","parallel","patchwork","princurve","psych","yaml")
for (p in packages) {
  v <- tryCatch(as.character(packageVersion(p)), error=function(e) "NOT_INSTALLED")
  cat(p, v, "\n")
}
