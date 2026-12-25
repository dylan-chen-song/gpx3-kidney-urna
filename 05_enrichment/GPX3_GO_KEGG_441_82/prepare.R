# Run in this folder. The frozen input subset contains counts and gates from GPX3_127_9/results/00_unit.csv.gz.
a <- read.csv("inputs/unit_gates.csv.gz",colClasses=c(gene="character"))
stopifnot(!anyDuplicated(a[c("pkg","gene")]),length(unique(a$pkg))==18)
a$pass <- with(a,total>B_total & !is.na(p) & p<0.05)
stopifnot(all(a$pass==a$pass_full))
by_study <- aggregate(pass ~ gene + study, a, any)
eligible <- aggregate(pass ~ gene, by_study,sum)
all_ids <- read.csv("inputs/panel_ids.csv",colClasses="character")
for (n in c(127,9)) {
  minStudies <- if(n==127) 3L else 4L
  v <- all_ids[all_ids$gene %in% eligible$gene[eligible$pass>=minStudies],]
  v$selected <- v[[paste0("set",n)]]
  stopifnot(nrow(v)==if(n==127)441 else 82, sum(v$selected=="1")==n, !anyDuplicated(v$entrez_id),all(all_ids$gene[all_ids[[paste0("set",n)]]=="1"] %in% v$gene))
  write.csv(v[c("gene","symbol","entrez_id","selected")],sprintf("inputs/genes_%d.csv",n),row.names=FALSE)
  cat(n,nrow(v),sum(v$selected=="1"),"\n")
}
