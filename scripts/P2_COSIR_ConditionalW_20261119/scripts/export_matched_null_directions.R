suppressPackageStartupMessages(library(Matrix))
base<-'../Paper2_Submission_Master_20261112/Analysis/paper2/GBM_Paper2_BiologicalDirections_Trajectory_MRI'
stats<-read.delim(file.path(base,'05_discovery_embedding/gene_matching_statistics.tsv'))
m<-readRDS(file.path(base,'02_freeze/mechanism_direction_vectors.rds'));gs<-rownames(m)
stats<-stats[match(gs,stats$gene),];f0tab<-read.delim(file.path(base,'data/03_backbone/F0_frozen_loadings.tsv'));v<-setNames(f0tab$F0_loading,f0tab$gene)[gs];f0<-v/sqrt(sum(v^2));U<-readRDS(file.path(base,'data/03_backbone/discovery_q99_subspace_U.rds'))[gs,,drop=FALSE]
fields<-c('detection_rate','mean_z','var_z','moran_median','abs_F0_loading','coverage')
std<-function(x){s<-sd(x,na.rm=TRUE);if(!is.finite(s)||s==0)rep(0,length(x)) else (x-mean(x,na.rm=TRUE))/s}
feat<-sapply(stats[fields],std);rownames(feat)<-gs
seedline<-grep('^mechanism_embedding_null:',readLines(file.path(base,'00_config/random_seeds.yml')),value=TRUE);seed<-as.numeric(trimws(sub('^[^:]+:','',seedline)));set.seed(seed%%.Machine$integer.max)
archived<-readRDS(file.path(base,'13_nulls/mechanism_embedding_null_full.rds'));B<-1000;all<-matrix(0,length(gs),B*ncol(m));cols<-character(B*ncol(m));check<-list();membership<-list()
for(j in seq_len(ncol(m))){
 name<-colnames(m)[j];mg<-gs[m[,j]!=0];cent<-colMeans(feat[mg,,drop=FALSE]);cand<-setdiff(gs,mg);dist<-apply(feat[cand,,drop=FALSE],1,function(x)sqrt(sum((x-cent)^2)));w<-exp(-.5*dist^2);w<-w/sum(w);energies<-numeric(B)
 for(b in seq_len(B)){
  picked<-sample(cand,size=min(length(mg),length(cand)),replace=FALSE,prob=w);vec<-setNames(rep(0,length(gs)),gs);vec[picked]<-1;mt<-vec-f0*sum(f0*vec);ar<-U%*%crossprod(U,mt);energies[b]<-sum(ar^2)/sum(mt^2);at<-(j-1)*B+b;all[,at]<-ar/sqrt(sum(ar^2));cols[at]<-paste0(name,'__',b);membership[[at]]<-data.frame(program=name,draw=b,gene=picked)
 }
 check[[j]]<-data.frame(program=name,max_abs_energy_difference=max(abs(energies-archived[[name]])))
}
check<-do.call(rbind,check);print(check);stopifnot(max(check$max_abs_energy_difference)<1e-12)
colnames(all)<-cols;writeBin(as.double(all),'inputs/matched_null_directions_f64.bin',size=8,endian='little');write.table(data.frame(column=seq_along(cols)-1,name=cols),'inputs/matched_null_direction_columns.tsv',sep='\t',row.names=FALSE,quote=FALSE);write.table(data.frame(gene=gs),'inputs/matched_null_direction_genes.tsv',sep='\t',row.names=FALSE,quote=FALSE);write.table(do.call(rbind,membership),'inputs/matched_null_gene_memberships.tsv',sep='\t',row.names=FALSE,quote=FALSE);write.table(check,'manifests/matched_null_reproduction.tsv',sep='\t',row.names=FALSE,quote=FALSE)
cat('Archived matched nulls regenerated exactly with unchanged seed, matching, gene pool and U8; originals not modified\n')
