# Export frozen measured spatial coordinates/scores. No score/model estimation.
# The startup C.UTF-8 locale is unavailable on this Windows installation.
# Set UTF-8 before resolving the installed user library; this is process-local.
stopifnot(nzchar(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8")))
arg <- grep("^--file=",commandArgs(),value=TRUE)[1]
sp <- sub("^--file=","",arg)
OUT <- file.path(dirname(sp),"..")
BASE <- file.path(OUT,"..")
SCI <- file.path(BASE,"GBM_Paper2_BiologicalDirections_Trajectory_MRI")
store <- readRDS(file.path(SCI,"06_discovery_spatial_reproducibility","discovery_mechanism_scores.rds"))
metrics <- read.delim(file.path(SCI,"06_discovery_spatial_reproducibility","mechanism_spatial_metrics_section.tsv"))
programs <- c("VASCULAR","HYPOXIA","IMMUNE","ECM","NEURAL","REACTIVE")
stopifnot(length(store)==41L,nrow(metrics)==41L*6L)
ranks <- aggregate(abs(metrics$Moran_k6),list(cohort=metrics$cohort,patient=metrics$patient,section=metrics$section),mean)
names(ranks)[4] <- "mean_absolute_Moran_k6"
ranks <- ranks[order(-ranks$mean_absolute_Moran_k6,ranks$cohort,ranks$section),]
ranks$overall_rank <- seq_len(nrow(ranks))
reps <- ranks[!duplicated(ranks$cohort),]
main <- ranks[1,]
fmt <- function(x)sprintf("%.17g",x)
ranking_out <- ranks;ranking_out$mean_absolute_Moran_k6 <- fmt(ranking_out$mean_absolute_Moran_k6)
write.table(ranking_out,file.path(OUT,"data","section_selection_ranking.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
reps_out <- reps;reps_out$mean_absolute_Moran_k6 <- fmt(reps_out$mean_absolute_Moran_k6)
write.table(reps_out,file.path(OUT,"data","source_representatives.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
export_section <- function(s,dest){
 S <- s$scores[["8"]][,programs,drop=FALSE]
 cd <- as.data.frame(s$coords)
 stopifnot(identical(s$barcode,cd$barcode),identical(s$barcode,rownames(S)),all(is.finite(S)),!anyDuplicated(s$barcode))
 z <- data.frame(cohort=s$cohort,patient=s$patient,section=s$section,barcode=s$barcode,pxl_col=cd$pxl_col,pxl_row=cd$pxl_row,n_genes=s$n_genes,n_genes_usable=s$n_genes_usable,stringsAsFactors=FALSE,check.names=FALSE)
 for(j in programs)z[[j]] <- fmt(S[,j])
 write.table(z,dest,sep="\t",quote=FALSE,row.names=FALSE)
}
which_main <- which(vapply(store,function(s)s$cohort==main$cohort&&s$section==main$section,logical(1)))
stopifnot(length(which_main)==1L)
selected <- store[[which_main]]
export_section(selected,file.path(OUT,"data","main_section_spot_scores.tsv"))
stopifnot(requireNamespace("FNN",quietly=TRUE))
xy <- as.matrix(as.data.frame(selected$coords)[,c("pxl_row","pxl_col")])
nn <- FNN::get.knn(xy,k=6L)$nn.index
nnout <- data.frame(barcode=selected$barcode,nn,check.names=FALSE)
names(nnout)[-1] <- paste0("neighbor_",1:6)
write.table(nnout,file.path(OUT,"data","main_section_k6_neighbors.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
verification <- do.call(rbind,lapply(programs,function(p){
 z <- selected$scores[["8"]][,p];zc <- z-mean(z)
 calc <- sum(zc*rowMeans(matrix(zc[nn],nrow=nrow(nn))))/sum(zc^2)
 ref <- metrics$Moran_k6[metrics$cohort==selected$cohort&metrics$section==selected$section&metrics$mechanism==p]
 stopifnot(length(ref)==1L,abs(calc-ref)<1e-12)
 data.frame(program=p,recomputed=fmt(calc),frozen=fmt(ref),absolute_error=fmt(abs(calc-ref)))
}))
write.table(verification,file.path(OUT,"qa","MAP_MORAN_VERIFICATION.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
meta <- do.call(rbind,lapply(store,function(s)data.frame(cohort=s$cohort,patient=s$patient,section=s$section,n_spots=length(s$barcode),n_genes=s$n_genes,n_genes_usable=s$n_genes_usable)))
write.table(meta,file.path(OUT,"data","score_store_inventory.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
for(i in seq_len(nrow(reps))){
 pick <- which(vapply(store,function(s)s$cohort==reps$cohort[i]&&s$section==reps$section[i],logical(1)))
 export_section(store[[pick]],file.path(OUT,"data",paste0("source_example_",reps$cohort[i],".tsv")))
}
cat("Main section: ",selected$cohort,"::",selected$section,"; patient ",selected$patient,"; ",length(selected$barcode)," spots\n",sep="")
print(main)

