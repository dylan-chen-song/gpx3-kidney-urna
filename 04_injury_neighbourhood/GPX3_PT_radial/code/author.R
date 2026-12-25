args=commandArgs(TRUE)
w=args[2];dir.create(w,recursive=T,showWarnings=F)
a=readRDS(gzcon(gzfile(args[1],"rb")))
im=attr(a,"images");md=attr(a,"meta.data");print(names(im));print(dim(md)); print(head(rownames(md)))
set.seed(1);random=sample(seq_len(nrow(md)),50000)
write.csv(data.frame(index=seq_along(random),cell=rownames(md)[random]),file.path(w,'random.csv'),row.names=FALSE)
genes=c("ICAM1","CXCL1","CCL2","MMP7","COL1A1","COL3A1","PDGFRA","CD14","LYZ","S100A9","CLEC10A","HLA-DQA1","ITGAX","GPX3")
for(n in names(im)){
 i=im[[n]];bb=attr(i,'boundaries')[['centroids']]; id=attr(bb,'cells');xy=attr(bb,'coords')
 print(c(n,length(id),sum(id %in% rownames(md)),dim(xy)));print(head(xy,2))
 stopifnot(all(id %in% rownames(md)))
 df=data.frame(cell=id,x=xy[,1],y=xy[,2],sample=md[id,'Specimen_ID'],fov=md[id,'FOV'],label=md[id,'Annotation.Lvl2'],rand=match(id,rownames(md)[random],nomatch=0))
 writeBin(as.double(xy),file.path(w,paste0(n,"_centers.bin")),endian="little")
 write.csv(df,file.path(w,paste0(n,'_centers.csv')),row.names=F)
 mo=attr(i,'molecules')[["molecules"]]
 print(class(mo));print(head(names(mo)));print(names(attributes(mo)))
 if(!is.list(mo))mo=attr(mo,'.Data')
 for(g in genes){
 v=attr(mo[[g]],"coords")
 if(is.null(v))next
 writeBin(as.double(v), file.path(w,paste0(n,'_',g,'.bin')),endian='little')
 }
}
