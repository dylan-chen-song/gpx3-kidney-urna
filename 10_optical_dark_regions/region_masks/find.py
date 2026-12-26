"""Run with numpy scipy, path to the 4x4 upfront archive."""
from pathlib import Path
import numpy as np, scipy.ndimage as nd,sys,csv
from concurrent.futures import ThreadPoolExecutor
def detect(f):
 a=np.load(f);mem=a['g'].astype('f');dapi=a['b'].astype('f')
 def norm(m):
  lo,hi=np.percentile(m,[2,90]);return np.clip((m-lo)/(hi-lo),0,1.65).astype('f')
 g=nd.gaussian_filter(norm(mem),1.6);b=nd.gaussian_filter(norm(dapi),1.4)
 low=(g<.20)&(b<.22)
 low=nd.binary_opening(nd.binary_closing(low,iterations=3),iterations=4)
 lab,n=nd.label(low);areas=np.bincount(lab.ravel());out=[]
 for i,(sy,sx) in enumerate(nd.find_objects(lab),1):
  if areas[i]<1250 or areas[i]>35000:continue
  y=(sy.start+sy.stop)//2;x=(sx.start+sx.stop)//2;h=sy.stop-sy.start;l=sx.stop-sx.start
  if min(x,y,1064-x,1064-y)<100 or max(h,l)>177 or min(h,l)<34 or max(h,l)>2.35*min(h,l):continue
  sel=np.s_[y-100:y+100,x-100:x+100];q=nd.binary_fill_holes(lab[sel]==i)
  fill=q.sum()/(h*l)
  if fill<.40 or not q[100,100]:continue
  # ring profiles from centre in 40 angles outward from the cavity
  r=np.arange(100);angle=np.arange(40)[:,None]*np.pi/20
  I=(np.rint(100+np.sin(angle)*r).astype(int),np.rint(100+np.cos(angle)*r).astype(int))
  rad=np.argmax(~q[I],axis=1);rrel=r-rad[:,None]
  bg=b[sel][I];gg=g[sel][I]
  span=(rrel>0)&(rrel<33)
  ns=np.max(bg*span,axis=1);gs=np.max(gg*span,axis=1)
  nuc=(ns>.52).mean();wall=(gs>.42).mean()
  dark=(gg[rrel<-6].mean()+bg[rrel<-6].mean())/2
  if nuc<.45 or wall<.4 or np.percentile(rad,15)<15:continue
  score=q.sum()**.33*fill**.6*(nuc+.25)**1.3*(wall+.3)*(1-dark)*min(1,np.percentile(rad,15)/30)
  out.append([f.name[:6],x,y,q.sum(),int(l),int(h),nuc,wall,dark,score])
 return out
if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=5) as ex:rr=[r for t in ex.map(detect,sorted(Path(sys.argv[1]).glob('*_raw.npz'))) for r in t]
 print(len(rr))
 with open('candidates.csv','w') as f:
  o=csv.writer(f);o.writerow('FOV x y area w h nucleus membrane dark score'.split());o.writerows(sorted(rr,key=lambda q:-q[-1]))
