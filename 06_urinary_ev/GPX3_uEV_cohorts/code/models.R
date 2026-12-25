suppressPackageStartupMessages(library(edgeR))
options(stringsAsFactors=FALSE)
writeLines(capture.output(sessionInfo()),"results/R_session.txt")
readStudy=function(study) {
  x=as.matrix(read.delim(gzfile(paste0("intermediate/",study,".tsv.gz")),row.names=1, check.names=FALSE,quote="",comment.char=""))
  m=read.csv(paste0("intermediate/",study,"_meta.csv"),row.names=1,check.names=FALSE)
  stopifnot(identical(colnames(x),rownames(m)),!anyNA(x))
  list(x=x,m=m)
}
put=function(x,file) write.csv(x,file,row.names=FALSE,quote=TRUE)
matrixOut=function(x,tag) {
 f=gzfile(paste0("intermediate/",tag,"_normalized.csv.gz"),"wt");write.csv(data.frame(gene=rownames(x),x,check.names=FALSE),f,row.names=FALSE);close(f)
}
qc=function(y,tag,m){
 v=cpm(y); matrixOut(v,tag)
 put(data.frame(id=colnames(y),group=m$group,library_before_TMM=y$samples$lib.size,TMM=y$samples$norm.factors,genes_nonzero=colSums(y$counts>0),genes_cpm_ge1=colSums(v>=1),GPX3_CPM=v["GPX3",]),paste0("intermediate/",tag,"_QC.csv"))
}
do_seq=function(study,tag,case,ref){
 a=readStudy(study);sel=a$m$group %in% c(case,ref);m=a$m[sel,,drop=FALSE];x=a$x[,sel,drop=FALSE]
 g=factor(m$group,levels=c(ref,case));design=model.matrix(~g)
 y=DGEList(counts=x);keep=filterByExpr(y,design=design)
 y=calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method="TMM")
 qc(y,tag,m);y=estimateDisp(y,design,robust=TRUE)
 fit=glmQLFit(y,design,robust=TRUE);q=glmQLFTest(fit,coef=2)
 r=q$table;v=cpm(y);ans=data.frame(gene=rownames(r),log2FC=r$logFC,p=r$PValue,BH=p.adjust(r$PValue,"BH"),mean_logCPM=r$logCPM,F=r$F,ctrl_median_CPM=apply(v[,g==ref],1,median),case_median_CPM=apply(v[,g==case],1,median))
 put(ans,paste0("results/",tag,".csv"));saveRDS(list(design=design,test=q,keep=keep),paste0('intermediate/',tag,'_fit.rds'))
 cat(tag,table(g),nrow(ans),sum(ans$BH<.05),"\n")
}
a=readStudy("Dwivedi");y=calcNormFactors(DGEList(counts=a$x));qc(y,"Dwivedi",a$m)
a=readStudy("Zhao");m=a$m;g=factor(m$group,levels=c("DM","DN"));design=model.matrix(~g+age+sex,m);fit=eBayes(lmFit(a$x,design));t=topTable(fit,coef=2,number=Inf,sort.by="none",confint=TRUE);stopifnot(identical(rownames(a$x),rownames(t)))
ans=data.frame(gene=rownames(t),log2FC=t$logFC,p=t$P.Value,BH=t$adj.P.Val,lo=t$CI.L,hi=t$CI.R,mean_logsignal=t$AveExpr,ctrl_median_logsignal=apply(a$x[,g=="DM"],1,median),case_median_logsignal=apply(a$x[,g=="DN"],1,median))
put(ans,"results/Zhao.csv");saveRDS(fit,'intermediate/Zhao_fit.rds')
do_seq('Zhu','Zhu','DN','DM')
do_seq('Storage','Storage','Macro','Normo')
do_seq('UC','UC','Macro','HC')
do_seq('Zhu','ZhuHC','DN','HC')
