d=read.csv('summary/distance_summary.csv')
p=read.csv('summary/author_summary.csv')
u=read.csv('summary/distance_units.csv',colClasses=c(unit='character'))
x=subset(d,scope==2&strict==0&platform %in% c('Hamburg','Calgary'))
a=subset(p,strict==0&side=='nonN')
a=a[match(c('C','E','W'),a$cohort),]
x=x[match(c('Hamburg all','Calgary all','Hamburg shared246','Calgary shared246'),paste(x$platform,x$panel)),]
nameset=c('p_all','p_nonN','cells')
v=rbind(x[,nameset],a[,nameset])
labs=c('Hamburg','Calgary','Hamburg','Calgary','Calgary','Edinburgh','Washington')
y=c(8.6,7.7,6.0,5.1,3.4,2.5,1.6)
txt=function(x,y,label,size=.8,col='#203344',font=1,align=0)text(x,y,label,adj=c(align,.5),cex=size,col=col,font=font)
png('GPX3_GSE294965.png',width=1920,height=1250,res=170,type='quartz',bg='#FCFCFA')
par(mar=c(0,0,0,0),xaxs='i',yaxs='i',family='sans')
plot.new();plot.window(xlim=c(31,82),ylim=c(-.9,12.3))
teal='#006E68';gold='#B55719';slate='#485D70';grey='#DBE1E3'
txt(32.5,11.52,'GPX3 and the cell boundary',1.53,font=2)
txt(32.5,10.87,'Probability that a GPX3 spot is closer to the cell outline than another gene in the same cell',.9,slate)
points(32.9,10.12,pch=16,cex=1.12,col=teal);txt(33.8,10.12,'All assigned spots',.82,teal,2)
points(46,10.12,pch=18,cex=1.42,col=gold);txt(46.9,10.12,'Non-nuclear spots only',.82,gold,2)
txt(80.5,10.12,'50% = no preference',.82,slate,1,1)
rect(31,6.63,82,4.51,border=NA,col='#F1F4F4')
for(k in seq(45,65,5)){
 segments(k,1.12,k,9.45,col=if(k==50)'#7B909A' else grey,lwd=if(k==50)1.5 else .9,lty=if(k==50)2 else 1)
 txt(k,.76,paste0(k,'%'),.73,slate,1,.5)
}
txt(32.5,9.36,'PT MARKERS   /   FULL PANEL',.72,slate,2)
txt(32.5,6.77,'PT MARKERS   /   246 SHARED GENES',.72,slate,2)
txt(32.5,4.15,'AUTHOR PT   /   FULL PANEL',.72,slate,2)
for(k in 1:3)txt(c(69,74,80.5)[k],9.36,c('All','Non-nuc.','Cells')[k],.76,slate,2,1)
for(k in 1:7){
 yy=y[k];a1=v$p_all[k]*100;a2=v$p_nonN[k]*100
 txt(32.5,yy,labs[k],.91,font=2)
 segments(a1,yy,a2,yy,col='#A8B5BC',lwd=2.4)
 points(a1,yy,pch=16,cex=1.15,col=teal);points(a2,yy,pch=18,cex=1.55,col=gold)
 txt(69,yy,sprintf('%.2f',a1),.84,teal,2,1)
 txt(74,yy,sprintf('%.2f',a2),.84,gold,2,1)
 txt(80.5,yy,format(v$cells[k],big.mark=',',scientific=FALSE),.81,slate,1,1)
}
segments(32.5,.28,80.5,.28,col=grey)
txt(32.5,-.15,'Same cells for both comparisons in each row. Cells weighted equally. Distance ties count as one half.',.75,slate)
txt(32.5,-.56,sprintf('PT markers: at least two of LRP2, SLC5A2 and SLC5A12. Hamburg: %d Xenium slides. Other cohorts: CosMx.',sum(u$platform=='Hamburg' & u$scope==2 & u$strict==0 & u$panel=='all')),.75,slate)
dev.off()
