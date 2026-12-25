options(timeout=150,digits=16)
suppressPackageStartupMessages({library(clusterProfiler);library(org.Hs.eg.db);library(enrichplot)})

dir.create('results',showWarnings=FALSE);dir.create('objects',showWarnings=FALSE)
x=read.csv('inputs/joint_960.csv',colClasses='character')
y=read.csv('inputs/both_down_short.csv',colClasses='character')
stopifnot(nrow(x)==960,nrow(y)==94,!anyDuplicated(x$gene),!anyDuplicated(y$gene),setequal(y$gene,x$gene[tolower(x$both_down)=='true']))
m=AnnotationDbi::select(org.Hs.eg.db,keys=x$gene,keytype='SYMBOL',columns='ENTREZID')
stopifnot(nrow(m)==960,identical(m$SYMBOL,x$gene))
m$gene=m$SYMBOL;m$source="SYMBOL";ii=is.na(m$ENTREZID)
if(any(ii)){
 u=AnnotationDbi::select(org.Hs.eg.db,keys=m$gene[ii],keytype='ALIAS',columns=c('SYMBOL','ENTREZID'))
 stopifnot(nrow(u)==sum(ii),identical(u$ALIAS,m$gene[ii]))
 m$SYMBOL[ii]=u$SYMBOL;m$ENTREZID[ii]=u$ENTREZID;m$source[ii]='ALIAS'
}
stopifnot(!anyNA(m$ENTREZID),!anyDuplicated(m$ENTREZID))

ref=read.csv('inputs/ID_mapping.csv',colClasses='character')
stopifnot(identical(m$gene,ref$gene),identical(m$ENTREZID,ref$ENTREZID))
m$passed_8=as.integer(x$passed_8)
m$all_pass=m$passed_8==8
m$both_down=x$gene %in% y$gene
m$selected_2=m$all_pass & m$both_down
stopifnot(all(m$all_pass==(tolower(x$all_pass)=='true')),all(m$passed_8==as.integer(x$Calgary_passed_packages)+as.integer(x$Edinburgh_passed_packages)),
 all(m$both_down==(as.numeric(x$Calgary_BH)<.05 & as.numeric(x$Calgary_median_delta_pp)<0 & as.numeric(x$Edinburgh_BH)<.05 & as.numeric(x$Edinburgh_median_delta_pp)<0)),
 sum(m$all_pass)==203,sum(m$selected_2)==92,setequal(m$gene[m$both_down & !m$all_pass],c('UBE2C','MX1')),m$selected_2[m$gene=='GPX3'])
gates=read.csv('inputs/gates_8.csv',colClasses='character')
pass=sapply(c(paste0('C',1:4),paste0('E',1:4)),function(k){
 part=gates[gates$pkg==k,];stopifnot(nrow(part)==960,setequal(part$gene,m$gene))
 as.logical(part$keep[match(m$gene,part$gene)])
})
stopifnot(all(rowSums(pass)==m$passed_8))
m=cbind(m,pass)
sym=setNames(m$gene,m$ENTREZID)
for(k in c('BP','CC','MF','KEGG'))m[[paste0(k,'_annotated')]]=as.logical(ref[[paste0(k,'_annotated')]])
write.csv(m,'results/membership_960.csv',row.names=FALSE)
write.csv(m[m$all_pass,],'results/step1_203.csv',row.names=FALSE)
write.csv(m[m$selected_2,],'results/step2_92.csv',row.names=FALSE)
invisible(list2env(readRDS('inputs/KEGG_cache.rds'),envir=clusterProfiler:::get_KEGG_Env()))
writeLines(c(as.character(Sys.time()),capture.output(sessionInfo()),capture.output(formals(enrichGO)),capture.output(formals(enrichKEGG))),"versions.txt")
summary_list=list();all_hits=list();exos=list()
for(step in c('step1','step2')){
 bg=if(step=='step1') m$ENTREZID else m$ENTREZID[m$all_pass]
 sel=if(step=='step1') m$ENTREZID[m$all_pass] else m$ENTREZID[m$selected_2]
 stopifnot(all(sel %in% bg))
 for(ont in c('BP','CC','MF','KEGG')){
  tag=paste(step,ont,sep='_')
  cat('Running ',tag,'\n')
  a=if(ont=='KEGG') clusterProfiler::enrichKEGG(gene=sel,universe=bg) else clusterProfiler::enrichGO(gene=sel,OrgDb=org.Hs.eg.db,ont=ont,universe=bg)
  stopifnot(inherits(a,'enrichResult'))
  saveRDS(a,paste0('objects/',tag,'.rds'))
  tab=a@result;sig=as.data.frame(a)
  stopifnot(nrow(tab)>0, max(abs(p.adjust(tab$pvalue,'BH')-tab$p.adjust))<1e-11,!anyDuplicated(tab$ID))
  tab$KEGG_category=if(ont=='KEGG') tab$category else NA_character_
  if(ont!='KEGG')tab$subcategory=NA_character_
  tab$step=step;tab$category=ont;tab$passed_default=tab$ID %in% sig$ID
  tab$gene_symbols=vapply(strsplit(tab$geneID,'/',fixed=TRUE),function(ids)paste(sym[ids],collapse='/'),character(1))
  stopifnot(!any(grepl('(^|/)NA(/|$)',tab$gene_symbols)),all(tab$Count==lengths(strsplit(tab$geneID,'/',fixed=TRUE))))
  tab=tab[order(tab$pvalue,tab$ID),];hits=tab[tab$passed_default,]
  write.csv(tab,paste0('results/',tag,'_all.csv'),row.names=F,na='')
  write.csv(hits,paste0('results/',tag,'_default.csv'),row.names=F,na='')
  all_hits[[tag]]=hits
  n=unique(as.integer(sub('.*/','',tab$GeneRatio)));N=unique(as.integer(sub('.*/','',tab$BgRatio)))
  stopifnot(setequal(a@universe,intersect(bg,m$ENTREZID[m[[paste0(ont,'_annotated')]]])),length(n)==1,length(N)==1,length(a@universe)==N,n==sum(sel%in%a@universe))
  K=as.integer(sub('/.*','',tab$BgRatio))
  p=phyper(tab$Count-1,K,N-K,n,lower.tail=F)
  stopifnot(max(abs(p-tab$pvalue))<1e-11)
  summary_list[[tag]]=data.frame(step=step,category=ont,input_genes=length(sel),background=length(bg),mapped_genes=n,mapped_background=N,tested=nrow(tab),passed_default=nrow(hits),min_BH=min(tab$p.adjust),top_by_p=tab$Description[1])
  print(summary_list[[tag]],row.names=F)
  if(ont=='CC'){
   ids=c('GO:0070062','GO:1903561','GO:0065010','GO:0043230')
   z=tab[match(ids,tab$ID),];orig=read.csv('inputs/CC_annotation_membership.csv',check.names=FALSE,colClasses='character')
   for(j in seq_along(ids)){
    members=orig$ENTREZID[orig[[paste0(ids[j],'_all')]]=='TRUE']
    stopifnot(setequal(intersect(members,sel),strsplit(z$geneID[j],'/',fixed=TRUE)[[1]]),setequal(intersect(members,bg),a@geneSets[[ids[j]]]))
   }
   exos[[step]]=z
  }
 }
}
write.csv(do.call(rbind,summary_list),'results/summary.csv',row.names=F)
write.csv(do.call(rbind,all_hits),'results/default_hits.csv',row.names=F,na='')
write.csv(do.call(rbind,exos),'results/CC_vesicle_terms.csv',row.names=F,na='')
