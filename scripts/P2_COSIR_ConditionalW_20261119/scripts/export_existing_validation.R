suppressPackageStartupMessages(library(Matrix))
base<-'../Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI'
dir.create('inputs/existing_validation',showWarnings=FALSE)
datasets<-list(A=list(raw='data/05_validation_A/GSE194329_sections.rds',pre='09_validation_A_GSE194329/validation_A_preprocessed.rds'),B=list(raw='data/06_validation_B/OCT_sections.rds',pre='10_validation_B_GSE318562/OCT_preprocessed.rds'))
manifest<-list();at<-1L
for(cohort in names(datasets)){
 spec<-datasets[[cohort]];raw<-readRDS(file.path(base,spec$raw));pre<-readRDS(file.path(base,spec$pre))
 for(nm in names(pre)){
  r<-raw[[nm]];p<-pre[[nm]];x<-r$mat;if(!inherits(x,'dgCMatrix'))x<-as(x,'dgCMatrix');key<-paste(cohort,nm,sep='__');prefix<-file.path('inputs/existing_validation',key)
  writeBin(as.double(x@x),paste0(prefix,'_data.f64'),size=8,endian='little');writeBin(as.integer(x@i),paste0(prefix,'_indices.i32'),size=4,endian='little');writeBin(as.integer(x@p),paste0(prefix,'_indptr.i32'),size=4,endian='little')
  write.table(data.frame(gene=rownames(x)),paste0(prefix,'_genes.tsv'),sep='\t',row.names=FALSE,quote=TRUE);write.table(data.frame(barcode=colnames(x)),paste0(prefix,'_barcodes.tsv'),sep='\t',row.names=FALSE,quote=TRUE)
  write.table(as.data.frame(p$coords),paste0(prefix,'_coordinates.tsv'),sep='\t',row.names=FALSE,quote=TRUE);write.table(p$scores[['8']],paste0(prefix,'_frozen_scores.tsv'),sep='\t',row.names=TRUE,col.names=NA,quote=FALSE)
  manifest[[at]]<-data.frame(cohort=cohort,section=nm,patient=as.character(p$patient_id),gene_n=nrow(x),spot_n=ncol(x),prefix=prefix,source_raw=file.path(base,spec$raw),source_preprocessed=file.path(base,spec$pre));at<-at+1L
  cat('Exported original cohort',cohort,nm,'genes',nrow(x),'spots',ncol(x),'\n')
 }
 rm(raw,pre);gc()
}
write.table(do.call(rbind,manifest),'inputs/existing_validation_manifest.tsv',sep='\t',row.names=FALSE,quote=TRUE)
cat('ALL_ORIGINAL_VALIDATION_INPUTS_EXPORTED\n')
