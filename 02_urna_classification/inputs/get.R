for (k in c("E","W")){
 f=Sys.glob(paste0(Sys.getenv('ROOT'),'/gpx3_spatial_data/',k,'*/*rds.gz'))
 print(f)
 con=pipe(paste("gzcat",shQuote(f),"| gzip -dc"),"rb"); r=readRDS(con);close(con)
 m=attr(r,'meta.data')
 print(dim(m)); print(names(m));print(head(rownames(m)))
 if(length(m)){write.csv(m[1:3,],paste0(k,'test.csv'));saveRDS(m,paste0(k,'meta.rds'),compress=FALSE)}
 rm(r,m);gc()
}
