suppressPackageStartupMessages(library(Matrix))
base<-'../Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI'
a<-readRDS(file.path(base,'02_freeze/anchored_mechanism_directions.rds'))
stopifnot(all(c('7','8','9')%in%names(a)))
for(d in names(a))write.table(data.frame(gene=rownames(a[[d]]),a[[d]],check.names=FALSE),paste0('inputs/frozen_projected_d',d,'.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
for(file in c('F0_frozen_loadings.tsv','eligible_genes_200.tsv','discovery_preprocessing_manifest.yml','discovery_residualization_manifest.yml'))file.copy(file.path(base,'data/03_backbone',file),file.path('inputs',file),overwrite=TRUE)
file.copy(file.path(base,'07_discovery_coupling_geometry/consensus_coupling_matrix.tsv'),'inputs/W_frozen_reference.tsv',overwrite=TRUE)
# Use one archived validation section to establish exact porting equivalence.
pre<-readRDS(file.path(base,'09_validation_A_GSE194329/validation_A_preprocessed.rds'))
raw<-readRDS(file.path(base,'data/05_validation_A/GSE194329_sections.rds'))
cat('pre names',paste(names(pre),collapse=';'),'raw names',paste(names(raw),collapse=';'),'\n')
nm<-names(pre)[1];p<-pre[[nm]];rr<-raw[[nm]]
cat('pre fields',paste(names(p),collapse=';'),'raw fields',paste(names(rr),collapse=';'),'\n')
eligible<-read.delim(file.path(base,'data/03_backbone/eligible_genes_200.tsv'))$gene
rawsmall<-as.matrix(rr$mat[eligible,,drop=FALSE])
write.table(data.frame(gene=rownames(rawsmall),rawsmall,check.names=FALSE),'inputs/archived_validation_input.tsv',sep='\t',row.names=FALSE,quote=FALSE)
write.table(p$scores[['8']],'inputs/archived_validation_scores_d8.tsv',sep='\t',row.names=TRUE,col.names=NA,quote=FALSE)
write.table(p$F0,'inputs/archived_validation_F0.tsv',sep='\t',row.names=FALSE,col.names='F0',quote=FALSE)
write.table(p$residual,'inputs/archived_validation_residual.tsv',sep='\t',row.names=TRUE,col.names=NA,quote=FALSE)
writeLines(capture.output(summary(as.numeric(rawsmall))),'inputs/archived_input_scale_summary.txt')
cat('Reference export complete, no frozen objects written\n')
