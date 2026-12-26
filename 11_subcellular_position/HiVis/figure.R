d=read.csv('GPX3_dge.csv')
s=read.csv('GPX3_HiVis.csv')
png("GPX3_HiVis.png",width=1750,height=1010,res=158,bg='#FAFAF8',type='quartz')
par(mar=c(3.4,0,0,0),family='sans',xaxs='i',yaxs='i')
plot.new();plot.window(xlim=c(-5.7,4.05),ylim=c(-.6,7.5))
txt=function(x,y,label,size=.85,color='#163447',bold=FALSE,adj=0)text(x,y,label,adj=c(adj,.5),cex=size,col=color,font=if(bold)2 else 1)
txt(-5.43,7.06,"GPX3   /   Two spatial comparisons",1.4,bold=TRUE)
txt(-5.43,6.55,"Dots show individual samples. Diamonds show pooled HiVis estimates. Zero indicates equal relative abundance.",.8)
for(i in -2:2){segments(i,.32,i,5.68,col=if(i==0)'#647483' else '#DFE6E8',lwd=if(i==0)1.6 else .8);txt(i,.07,as.character(i),.77,adj=.5)}
txt(-5.43,6.02,"PROXIMAL TUBULE    /    CYTOPLASM VS NUCLEUS",.83,'#087B78',TRUE)
txt(-5.43,2.55,"CALGARY    /    CANDIDATE LUMEN-FACING VS OPPOSITE",.83,'#A35424',TRUE)
txt(3.4,6.02,"Pooled FC",.8,bold=TRUE,adj=.5)
for(i in 1:5){
 co=c('C','E','W','C','C')[i];k=c(rep('Cyto_Nuc_PT',3),'Axis_cyto','Wall')[i]
 y=c(5.35,4.45,3.55,1.85,.95)[i];col=if(i<4)'#087B78' else '#A35424'
 a=d[d$contrast==k&d$cohort==co,];a=a[is.finite(a$log2fc),];p=a$log2fc[a$sample=='pooled']
 z=sort(a$log2fc[a$sample!='pooled']);n=length(z)
 txt(-5.43,y,c("Calgary","Edinburgh","Washington","PT cytoplasm","Wall sectors")[i],.94,bold=TRUE)
 txt(-3.49,y,if(i==3)'1 block' else paste0('n = ',n),.76,'#647483')
 segments(-2.58,y,2.55,y,col='#D3DEE0')
 if(i!=3)points(z,y+rep(c(.14,-.09,.045,-.175),length.out=n),pch=21,cex=1,bg=adjustcolor(col,alpha.f=.68),col='white',lwd=.8)
 points(p,y,pch=23,bg=col,col='#142F3D',cex=1.6,lwd=1.4)
 txt(3.4,y,sprintf("%.3fx",2^p),.94,col,TRUE,.5)
}
txt(.1,-.37,"log2 fold change",.85,bold=TRUE,adj=.5)
mtext("Direction uses image-based proxies. Sample counts exclude units with no GPX3 on either side.",side=1,line=1.32,adj=.03,col='#526A79',cex=.75)
dev.off()
