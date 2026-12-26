m=readRDS("Emeta.rds")
s=do.call(rbind,strsplit(rownames(m),"_"))
stopifnot(all(as.integer(s[,3])==as.numeric(as.character(m$FOV))))
write.csv(data.frame(pkg=paste0("E",match(s[,1],c("R1A","R2A","R3A","Nephr"))),fov=s[,3],id=s[,2],sample=m$Specimen_ID,pt=as.integer(m$Annotation.Lvl1=="PT"),area=m$Area,sub=m$Annotation.Lvl2), "E.csv",row.names=F)
m=readRDS("Wmeta.rds")
s=do.call(rbind,strsplit(rownames(m),"_"))
stopifnot(all(as.integer(s[,3])==as.numeric(as.character(m$fov))))
w=m[["RNA_nbclust_9d7145a9.f10b.453d.960e.322d9aecddcb_1_clusters"]]
write.csv(data.frame(pkg="W1",fov=s[,3],id=s[,4],sample="W_block",pt=as.integer(w=="PT"),area=m$Area,sub=w), "W.csv",row.names=F)
