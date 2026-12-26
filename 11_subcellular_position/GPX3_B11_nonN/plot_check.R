options(stringsAsFactors=FALSE)
a=read.csv("out/genes_633.csv")
m=read.csv("out/models.csv")
i=which(a$gene=="GPX3")
z=a[i,]
B=lm(mean_excess~log10(tx_len)+log10(median_total)+pt_share,data=a)
M=update(B,.~.+raw_pct)
stopifnot(length(i)==1,nrow(a)==633,max(abs(resid(B)-a$resid2))<1e-9,max(abs(resid(M)-a$B11_nonN_resid))<1e-9)
for (fit in list(B,M)){
 no=update(fit,data=a[-i,])
 p=predict(no,newdata=z,interval="prediction")
 row=if(length(coef(fit))==4) 1 else 2
 stopifnot(max(abs(as.numeric(p)-unlist(m[row,c("leftout_fit","loo_pi_lo","loo_pi_hi")])))<1e-8)
}
stopifnot(max(abs(resid(M)/(1-hatvalues(M))-a$B11_nonN_loo_resid))<1e-9)
cat("PASS: R independent OLS, all 633 residuals, leave-one-out and GPX3 prediction intervals\n")
navy='#172F46'; muted='#48637A'; teal='#087C78'; gold='#B45121'; bg='#FCFCFA';grid='#DFE5E6'
png('GPX3_B11_nonN.png',width=2040,height=1120,res=160,bg=bg,type='quartz')
par(family='sans',mar=c(0,0,0,0),xaxs='i',yaxs='i')
plot.new();plot.window(xlim=c(0,100),ylim=c(0,56))
tx=function(x,y,l,sz=.85,col=navy,b=1,ad=0)text(x,y,l,cex=sz,col=col,font=b,adj=c(ad,.5))
tx(3,52.4,"GPX3   /   Adding non-nuclear localization to B11",1.57,navy,2)
tx(3,49.3,"633 genes   •   9 CosMx packages, weighted equally   •   Calgary, Edinburgh and Washington",.91,muted)
segments(3,46.7,97,46.7,col=grid)
tx(3,44.1,"A    Where GPX3 lies among the genes",1.03,navy,2)
tx(55,44.1,"B    GPX3 outside-mask excess",1.03,navy,2)
tx(3,41.3,"Observed excess vs. other genes in the same local blocks (pp)",.80,muted)
tx(55,41.3,"Observed excess is +13.07 percentage points in both models.",.80,muted)
x=function(v) 7+v*.65
y=function(v) 24.5+v*.85
mx=max(a$raw_pct[-i])
rect(x(mx),y(-17.5),x(66),y(16),col='#FBF0E6',border=NA)
for (j in seq(-15,15,5)){
 segments(x(0),y(j),x(66),y(j),col=if(j==0)'#A0B4BF' else grid,lwd=if(j==0)1.35 else 1)
 tx(5.8,y(j),j,.73,muted,1,1)
}
for (j in seq(0,60,10))tx(x(j),7.9,paste0(j,'%'),.75,muted,1,.5)
tx(28,5.5,"Non-nuclear share of assigned spots",.83,navy,2,.5)
segments(x(mx),y(-17.5),x(mx),y(16),col=gold,lty=2)
points(x(a$raw_pct[-i]),y(a$mean_excess[-i]),pch=16,cex=.63,col=adjustcolor(teal,alpha.f=.43))
points(x(z$raw_pct),y(z$mean_excess),pch=21,cex=1.5,bg=gold,col='white',lwd=1.2)
tx(x(z$raw_pct)-1.3,y(z$mean_excess)+.15,'GPX3   63.42%',.86,gold,2,1)
tx(x(mx)-.8,y(-11.6),"Highest other gene",.74,gold,1,1)
tx(x(mx)-.8,y(-13.6),"54.70%",.83,gold,2,1)
segments(52.5,6,52.5,44,col=grid)
rect(55,37,56.4,38.3,col=teal,border=NA);tx(57.2,37.65,'Fitted',.82,muted)
rect(66,37,67.4,38.3,col=gold,border=NA);tx(68.2,37.65,'Residual',.82,muted)
for (k in 1:2){
 yy=c(31.8,23.6)[k]
 tx(55,yy+2.6,c("Original B11","B11 + non-nuclear share")[k],.93,navy,2)
 split=55+41*m$fit[k]/m$obs[k]
 rect(55,yy-1.66,split,yy+1.66,col=teal,border=NA)
 rect(split,yy-1.66,96,yy+1.66,col=gold,border=NA)
 tx((55+split)/2,yy,sprintf('%.2f',m$fit[k]),.87,'white',2,.5)
 tx((96+split)/2,yy,sprintf('+%.2f',m$resid[k]),.92,'white',2,.5)
}
segments(55,19.7,96,19.7,col=grid)
tx(55,17.3,'Predicting GPX3 from the other 632 genes',.93,navy,2)
tx(55,14.4,'Original residual',.85,muted);tx(86,14.4,'+11.52 pp',.95,navy,2)
tx(55,11.6,'With non-nuclear share',.85,muted);tx(86,11.6,'+4.54 pp',.95,gold,2)
tx(55,7.8,'The prediction extrapolates beyond the observed',.85,gold)
tx(55,5.65,'non-nuclear share of every comparator gene.',.85,gold)
segments(3,3.7,97,3.7,col=grid)
tx(3,1.9,'Panel A shows raw variables. Panel B adjusts for transcript length, abundance and PT share. Residual changes do not identify causal fractions.',.77,muted)
dev.off()
