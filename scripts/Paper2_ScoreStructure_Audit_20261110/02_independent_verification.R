if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8"))
root <- "Paper2_ScoreStructure_Audit_20261110"
inp <- file.path(root,"inputs"); out <- file.path(root,"results")
read_tsv <- function(f) read.delim(f,check.names=FALSE,stringsAsFactors=FALSE)
programs <- c("VASCULAR","HYPOXIA","IMMUNE","ECM","NEURAL","REACTIVE")
meta_all <- read_tsv(file.path(inp,"patients.tsv"))
weights <- read_tsv(file.path(inp,"normalized_weights.tsv"))
genes <- weights$gene
B <- as.matrix(weights[,programs]); rownames(B) <- genes
raw_A <- readRDS("GBM_Paper2_BiologicalDirections_Trajectory_MRI/02_freeze/anchored_mechanism_directions.rds")[["8"]]
check_B <- sweep(raw_A[genes,],2,colSums(abs(raw_A[genes,])),"/")
stopifnot(max(abs(check_B-B))<1e-13)
Xall <- as.matrix(read_tsv(file.path(inp,"gene_changes.tsv"))[,genes])
wtable <- read_tsv("GBM_Paper2_BiologicalDirections_Trajectory_MRI/07_discovery_coupling_geometry/consensus_coupling_matrix.tsv")
W <- as.matrix(wtable[,-1]); rownames(W) <- wtable[[1]]
W <- W[programs,programs]; diag(W) <- 0
den <- sum(abs(W[upper.tri(W)]))
Tfun <- function(C) sum(W*C)/(2*den)
center <- function(x, blocks) {
  for (idx in blocks) x[idx,] <- sweep(x[idx,,drop=FALSE],2,colMeans(x[idx,,drop=FALSE]),"-")
  x
}
part <- read_tsv(file.path(out,"gene_partitions.tsv"))
part <- part[part$partition==1L,]
stopifnot(identical(part$gene,genes))
mask <- part$half=="A"
Ba <- sweep(B*mask,2,colSums(abs(B*mask)),"/")
Bb <- sweep(B*(!mask),2,colSums(abs(B*(!mask))),"/")
summary <- read_tsv(file.path(out,"audit_summary.tsv"))
decomposition <- read_tsv(file.path(out,"same_cross_gene_decomposition.tsv"))
checks <- list()
maxerr <- 0
agree <- function(a,b) {
  err <- max(abs(a-b))
  if (err>1e-10) stop(sprintf("Independent verification failed, max error %.16g",err))
  maxerr <<- max(maxerr,err)
}
for (label in c("primary42","nested52")) {
  keep <- if (label=="primary42") meta_all$primary42 else rep(TRUE,nrow(meta_all))
  meta <- meta_all[keep,]; X <- Xall[keep,]
  blocks <- split(seq_len(nrow(meta)),meta$center)
  df <- nrow(meta)-length(blocks)
  R <- center(X,blocks); Sigma <- crossprod(R)/df
  C <- crossprod(R%*%B)/df
  D <- crossprod(B,sweep(B,1,diag(Sigma),"*"))
  entry <- decomposition[decomposition$cohort==label,]
  agree(c(Tfun(C),Tfun(D),Tfun(C-D)),c(entry$T_total,entry$T_same_gene,entry$T_cross_gene))
  folder <- file.path(out,label)
  null_gene <- read_tsv(file.path(folder,"gene_permutation_null.tsv"))$T
  agree((1+sum(null_gene>=Tfun(C)))/10001,entry$gene_permutation_p)
  for (draw in 1:3) {
    random_R <- as.matrix(read_tsv(file.path(folder,paste0("verify_gene_null_draw_",draw,".tsv"))))
    agree(colSums(random_R^2),colSums(R^2))
    agree(Tfun(crossprod(random_R%*%B)/df),null_gene[draw])
  }
  sd_gene <- sqrt(diag(Sigma)); Corr <- Sigma/outer(sd_gene,sd_gene)
  L <- sweep(B,1,sd_gene,"*")
  for (kind in c("matched","unrestricted")) {
    permutations <- as.matrix(read_tsv(file.path(folder,paste0("verify_geometry_",kind,"_indices.tsv"))))
    ref <- read_tsv(file.path(folder,paste0("geometry_",kind,"_null.tsv")))$T
    for (i in seq_len(nrow(permutations))) {
      Lp <- L[permutations[i,],]
      agree(crossprod(Lp),crossprod(L))
      agree(Tfun(crossprod(Lp,Corr%*%Lp)),ref[i])
    }
    agree((1+sum(ref>=Tfun(C)))/10001,summary[summary$cohort==label,paste0("geometry_",kind,"_p")])
  }
  pi <- as.matrix(read_tsv(file.path(folder,"patient_permutation_indices.tsv")))
  counts <- as.matrix(read_tsv(file.path(folder,"patient_bootstrap_counts.tsv")))
  decomp_boot <- read_tsv(file.path(folder,"decomposition_bootstrap.tsv"))
  for (unit in c(FALSE,TRUE)) {
    a <- X%*%Ba; b <- X%*%Bb
    if (unit) {a <- a/sqrt(rowSums(a^2)); b <- b/sqrt(rowSums(b^2))}
    ac <- center(a,blocks); bc <- center(b,blocks)
    mode <- if (unit) "unit_half_vectors" else "original_half_scores"
    point <- Tfun((crossprod(ac,bc)+crossprod(bc,ac))/(2*df))
    halves <- read_tsv(file.path(out,"crosshalf_summary.tsv"))
    hs <- halves[halves$cohort==label & halves$mode==mode,]
    agree(point,hs$T)
    null <- read_tsv(file.path(folder,paste0("crosshalf_",mode,"_primary_null.tsv")))$T
    boot <- read_tsv(file.path(folder,paste0("crosshalf_",mode,"_primary_bootstrap.tsv")))$T
    agree(unname(quantile(boot,c(.025,.975))),c(hs$ci_low,hs$ci_high))
    agree((1+sum(null>=point))/10001,hs$permutation_p)
    for (i in 1:128) {
      agree(Tfun(crossprod(ac,bc[pi[i,],])/df),null[i])
      idx <- rep(seq_len(nrow(X)),counts[i,])
      new_blocks <- split(seq_along(idx),meta$center[idx])
      aa <- center(a[idx,],new_blocks); bb <- center(b[idx,],new_blocks)
      agree(Tfun(crossprod(aa,bb)/df),boot[i])
      if (!unit) {
        rr <- center(X[idx,],new_blocks)
        sig <- crossprod(rr)/df
        cc <- crossprod(rr%*%B)/df
        dd <- crossprod(B,sweep(B,1,diag(sig),"*"))
        agree(c(Tfun(cc),Tfun(dd),Tfun(cc-dd)),unlist(decomp_boot[i,c("T_total","T_same_gene","T_cross_gene")]))
      }
    }
  }
  agree(unname(quantile(decomp_boot$T_cross_gene,c(.025,.975))),c(entry$cross_gene_ci_low,entry$cross_gene_ci_high))
  tests <- read_tsv(file.path(out,"primary_tests.tsv"))
  agree(p.adjust(tests$raw_p,"holm"),tests$holm_three_primary_p)
  checks[[label]] <- data.frame(cohort=label,status="PASS",T_total=Tfun(C),T_same_gene=Tfun(D),
                                T_cross_gene=Tfun(C-D),null_draws_checked_gene=3,
                                geometry_draws_checked_each=32,half_null_draws_checked_each=128,
                                bootstrap_draws_checked_each=128,max_absolute_difference=maxerr)
}
result <- do.call(rbind,checks)
write.table(result,file.path(out,"INDEPENDENT_R_VERIFICATION.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
capture.output(sessionInfo(),file=file.path(out,"R_VERIFICATION_SESSION.txt"))
print(result,row.names=FALSE)
