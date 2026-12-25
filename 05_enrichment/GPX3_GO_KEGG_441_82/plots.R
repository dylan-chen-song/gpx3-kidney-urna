# Generate descriptive bubble charts from the unfiltered test tables.
# No analysis parameters, result objects, or cutoffs are modified.
suppressPackageStartupMessages(library(ggplot2))
dir.create("figures",showWarnings=FALSE)
info=read.csv('results/summary.csv')
stopifnot(all(info$passed_default==0))
draw=function(n,type) {
  cats=if(type=='GO') c('BP','CC','MF') else 'KEGG'
  titles=c(BP='BP    Biological process',CC='CC    Cellular component',MF='MF    Molecular function',KEGG='KEGG    Human pathways')
  x=do.call(rbind,lapply(cats,function(ont){
    a=readRDS(sprintf('objects/%s_%d.rds',ont,n))
    stopifnot(nrow(as.data.frame(a))==0)
    r=a@result
    r=head(r[order(r$pvalue,r$ID),],10)
    r$panel=ont
    r
  }))
  x$ratio=x$Count/as.numeric(sub('.*/','',x$GeneRatio))
  x$label=stringr::str_wrap(x$Description,width=48)
  x$label=sub('^([a-z])','\\U\\1',x$label,perl=TRUE)
  P=info[info$candidates==n & info$category %in% cats,]
  x$panel=factor(x$panel,levels=cats,labels=unname(titles[cats]))
  x$label=factor(x$label,levels=rev(unique(x$label)))
  stopifnot(nlevels(x$label)==nrow(x))
  maxx=if(n==127)if(type=='GO').32 else .16 else if(type=='GO')1 else .40
  ticks=seq(0,maxx,length.out=if(maxx==1)6 else 5)
  pal=c('#AD3458','#D57555','#D9B979','#60A9A7','#356C95')
  navy='#163049';teal='#136B70';muted='#4A6177'
  lab=paste0(type,' enrichment   /   ',n,' candidate genes')
  sub=paste0(if(n==127)'Positive in at least three studies' else 'Positive in all four studies','     |     ',P$input_background[1],' background genes supplied     |     No terms passed the default filters')
  den=paste(paste0(P$category,'  ',P$annotated_candidates,' / ',P$annotated_background),collapse='     ')
  msg=paste0('Annotated candidates / background     ',den,'\n','Up to 10 terms per category by nominal P. Labels beside bubbles show BH-adjusted P. Bubble area encodes gene count.')
  maxct=max(x$Count)
  breaks=if(maxct<=3)1:maxct else if(maxct<=9)c(2,4,6,8) else if(maxct<20)c(4,8,12) else c(5,15,25,35)
  plot=ggplot(x,aes(ratio,label))+
    geom_point(aes(size=Count,fill=p.adjust),shape=21,stroke=.35,color='#244E65')+
    geom_text(aes(label=sprintf('%.3f',p.adjust)),position=position_nudge(x=maxx*.049),hjust=0,color=navy,family='Arial',size=3.15)+
    facet_grid(rows=vars(panel),scales='free_y',space='free_y')+
    scale_x_continuous(breaks=ticks,labels=scales::label_percent(accuracy=1),limits=c(0,1.075*maxx),expand=expansion(mult=c(.02,.025)))+
    scale_y_discrete(expand=expansion(add=.72))+
    scale_size_area(name='Hit count',max_size=7,breaks=breaks)+
    scale_fill_gradientn(name='BH-adjusted P',colours=pal,limits=c(0,1),breaks=c(0,.25,.5,.75,1))+
    guides(size=guide_legend(order=1,nrow=1,override.aes=list(fill='#87B6BC')),fill=guide_colourbar(order=2,barwidth=unit(39,'mm'),barheight=unit(3.1,'mm')))+
    labs(title=lab,subtitle=sub,caption=msg,x='Gene ratio  (hits / annotated candidates)',y=NULL)+
    theme_minimal(base_size=11,base_family='Arial')+
    theme(plot.title.position='plot',plot.caption.position='plot',plot.title=element_text(face='bold',size=20,color=navy,margin=margin(b=5)),plot.subtitle=element_text(color=teal,size=11,margin=margin(b=6)),
          plot.caption=element_text(hjust=0,size=9.5,color=muted,lineheight=1.3,margin=margin(t=12)),plot.margin=margin(17,23,16,18),axis.title.x=element_text(color=navy,size=10,margin=margin(t=8)),axis.text.y=element_text(hjust=1,color=navy,size=10.4,lineheight=.99,margin=margin(r=8)),axis.text.x=element_text(size=9,color=muted),panel.grid.minor=element_blank(),panel.grid.major.x=element_line(color='#D9E3EA',linewidth=.38),panel.grid.major.y=element_line(color='#EEF2F5',linewidth=.35),strip.text.y.right=element_text(angle=-90,colour=teal,size=10.5,face='bold',margin=margin(5,6,5,6)),strip.background=element_rect(fill='#E7F2F2',colour=NA),panel.spacing.y=unit(3.5,'mm'),legend.position='top',legend.justification='left',legend.key.width=unit(8,'mm'),legend.text=element_text(size=9,colour=muted),legend.title=element_text(size=10,face='bold',colour=navy),legend.margin=margin(4,0,4,0),plot.background=element_rect(fill='white',colour=NA))
  built=ggplot_build(plot)
  stopifnot(nrow(built$data[[1]])==nrow(x),!anyNA(built$data[[1]]$x))
  stem=sprintf('figures/%s_%d',type,n)
  height=if(type=='GO')15.4 else 6.8
  ggsave(paste0(stem,'.pdf'),plot,width=11.3,height=height,device=cairo_pdf)
  ggsave(paste0(stem,'.png'),plot,width=11.3,height=height,device=ragg::agg_png,dpi=300)
}
for(n in c(127L,9L))for(type in c('GO','KEGG'))draw(n,type)
