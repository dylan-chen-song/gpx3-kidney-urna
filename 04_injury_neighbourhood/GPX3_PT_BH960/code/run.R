args=commandArgs(TRUE)
d=args[1]
pairs=read.csv(file.path(d,"pairs.csv"),stringsAsFactors=FALSE)
options(digits=17)
for (st in c("Calgary","Edinburgh")){
 u=subset(pairs,study==st)
 n=ifelse(st=="Calgary",17,13)
 by_gene=split(u,u$gene)
 stopifnot(length(by_gene)==960)
 tbl=do.call(rbind,lapply(by_gene,function(x){
  delta=x$delta_pp
  stopifnot(length(delta)==n, all(is.finite(delta)))
  nonzero=delta[delta!=0]
  ranks=rank(abs(nonzero),ties.method="average")
  vp=sum(ranks[nonzero>0]);vm=sum(ranks[nonzero<0])
  if(!length(nonzero)){p=1}
  else if(anyDuplicated(abs(nonzero))){
   sums=0
   for (a in ranks) sums=c(sums+a,sums-a)
   p=mean(abs(sums)>=abs(vp-vm))
  } else {
   test=wilcox.test(nonzero,mu=0,alternative="two.sided",exact=TRUE,correct=FALSE)
   stopifnot(test$statistic==vp)
   p=test$p.value
  }
  data.frame(gene=x$gene[1],n=n,down=sum(delta<0),up=sum(delta>0),equal=sum(delta==0),
    median_ref_pp=median(x$low),median_inj_pp=median(x$high),median_delta_pp=median(delta),
    passed_packages=length(unique(x$pkg[x$keep=="True"])),Wplus=vp,Wminus=vm,p_exact=p)
 }))
 tbl$BH=p.adjust(tbl$p_exact,method='BH',n=960)
 tbl$sig_down=tbl$BH<.05 & tbl$median_delta_pp<0
 tbl$sig_up=tbl$BH<.05 & tbl$median_delta_pp>0
 for(k in c("p_exact","BH","median_delta_pp")){
  tbl[[paste0(k,"_rank")]]=rank(tbl[[k]],ties.method="min")
  tbl[[paste0(k,"_ties")]]=ave(seq_len(nrow(tbl)),tbl[[k]],FUN=length)
 }
 tbl=tbl[order(tbl$BH,tbl$median_delta_pp,tbl$gene),]
 write.csv(tbl,file.path(d,paste0(st,"_960.csv")),row.names=FALSE)
 print(st);print(c(sum(tbl$sig_down),sum(tbl$sig_up),sum(tbl$BH<.05)))
 print(tbl[tbl$gene=="GPX3",]);print(table(tbl$passed_packages))
}
