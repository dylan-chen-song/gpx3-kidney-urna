# From this directory run Rscript --vanilla run.R, followed by Rscript --vanilla plots.R
options(timeout=180)
suppressPackageStartupMessages({
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(enrichplot)
})
dir.create('results',showWarnings=FALSE)
dir.create('objects',showWarnings=FALSE)
writeLines(c(as.character(Sys.time()),capture.output(sessionInfo()),capture.output(formals(enrichGO)),capture.output(formals(enrichKEGG))),"versions.txt")
stats=list()
for (n in c(127L,9L)) {
  x=read.csv(sprintf("inputs/genes_%s.csv",n),colClasses="character")
  bg=x$entrez_id
  candidates=bg[x$selected=='1']
  stopifnot(length(candidates)==n,!anyDuplicated(bg),length(bg)==if(n==127)441L else 82L)
  sym=setNames(x$symbol,bg)
  for (lib in c("BP","CC","MF","KEGG")) {
    nm=paste(lib,n,sep="_")
    cat("Running",nm,"\n")
    if (lib=="KEGG") {
      a=clusterProfiler::enrichKEGG(gene=candidates,universe=bg)
    } else {
      a=clusterProfiler::enrichGO(gene=candidates,OrgDb=org.Hs.eg.db,ont=lib,universe=bg)
    }
    stopifnot(inherits(a,"enrichResult"))
    saveRDS(a,file.path("objects",paste0(nm,".rds")))
    tab=a@result
    sig=as.data.frame(a)
    stopifnot(all.equal(unname(p.adjust(tab$pvalue,method="BH")),unname(tab$p.adjust),tolerance=1e-10)==TRUE)
    tab$passed_default=tab$ID %in% sig$ID
    tab$gene_symbols=vapply(strsplit(tab$geneID,"/",fixed=TRUE),function(g)paste(unname(sym[g]),collapse="/"),character(1))
    stopifnot(!any(grepl("(^|/)NA(/|$)",tab$gene_symbols)),all(tab$Count==lengths(strsplit(tab$geneID,"/",fixed=TRUE))))
    tab=tab[order(tab$pvalue,tab$ID),]
    write.csv(tab,file.path("results",paste0(nm,".csv")),row.names=FALSE,na="")
    cnt=unique(sub(".*/","",tab$GeneRatio)); N=unique(sub(".*/","",tab$BgRatio))
    stopifnot(length(cnt)==1,length(N)==1)
    stats[[nm]]=data.frame(candidates=n,category=lib,input_background=length(bg),annotated_candidates=cnt,annotated_background=N,tested=nrow(tab),passed_default=nrow(sig),min_p_adjust=min(tab$p.adjust),best_term=tab$Description[1])
    print(stats[[nm]],row.names=FALSE)
    if(nrow(sig)>0) print(sig[,c('ID','Description','pvalue','p.adjust','qvalue')],row.names=FALSE)
  }
}
write.csv(do.call(rbind,stats),"results/summary.csv",row.names=FALSE)
