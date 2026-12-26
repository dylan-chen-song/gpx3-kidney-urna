import pandas as pd,numpy as np
from pathlib import Path
rng=np.random.default_rng(81)
s=pd.read_csv('screen.csv').set_index('cid')
G=pd.read_csv('panel.csv').gene.tolist();gp=G.index('GPX3')
ten="SPP1 S100A6 PIEZO2 CD24 MTRNR2L1 IL11 MIF NEAT1 HSPB1 VTN".split()
groups={'all':None,'ten':ten,'PT':'LRP2 SLC5A2 SLC5A12'.split(),'DAPI3':'HSPB1 MTRNR2L1 VTN'.split()}
def convert(v):
 v=v.copy()
 v['donor']=s.loc[v.cid,'donor'].values
 return v
res=[]
def calc(d,mode):
 d=d[d.g>=0].copy();d['pos']=(d.val>0).astype(float)
 for name,genes in groups.items():
  if genes is None:q=d[d.g!=gp]
  else:q=d[d.g.isin([G.index(g) for g in genes])]
  tar=d.loc[d.g==gp,['cid','unit','val','pos']].copy()
  e=q.groupby(['cid','unit']).agg(exp=('pos','mean'),n=('pos','size'),expect=('val','mean')).reset_index()
  match=tar.merge(e,on=['cid','unit']);match=match[match.n>=(3 if name=='all' else 1)].copy()
  if name=='all':
   assert len(match)==int(ag.loc[mode,'n'])
   # per target win with ties
   match['win']=0.
   p=q.groupby(['cid','unit']).val.apply(lambda x:np.sort(x.values)).to_dict()
   for k,idx in match.groupby(['cid','unit']).groups.items():
    a=p[k];y=match.loc[idx,'val'].values
    match.loc[idx,'win']=(np.searchsorted(a,y,'left')+np.searchsorted(a,y,'right'))/(2*len(a))
  else:match['win']=np.nan
  match['dc']=match.val-match.expect
  z=convert(match.groupby('cid').agg(n=('pos','size'),t=('pos','mean'),ref=('exp','mean'),dcos=('dc','mean'),win=('win','mean')).reset_index())
  g=z.groupby('donor');y=g[['t','ref','dcos','win']].mean();y['n']=g.n.sum();y['regions']=g.size()
  for support in [0,1]:
   v=y[(y.n>=20)&(y.regions>=3)] if support else y
   if not len(v):continue
   a=(v.t-v.ref)*100;lo,hi=np.percentile(rng.choice(a.values,(10000,len(v))).mean(1),[2.5,97.5]) if len(v)>=4 else (np.nan,np.nan)
   wl,wh=np.percentile(rng.choice(v.win.values,(10000,len(v))).mean(1),[2.5,97.5]) if name=='all' and len(v)>=4 else (np.nan,np.nan)
   res.append(dict(mode=mode,baseline=name,support=support,donors=len(v),regions=v.regions.sum(),n=v.n.sum(),t=v.t.mean(),ref=v.ref.mean(),diff=a.mean(),lo=lo,hi=hi,dcos=v.dcos.mean(),win=v.win.mean(),win_lo=wl,win_hi=wh))
   if name=='all' and not support:assert abs(ag.loc[mode,'diff']-a.mean())<.0001
ag=pd.read_csv('all_genes.csv').query("gene=='GPX3'").set_index('mode')
x=pd.read_csv('anchors.csv.gz').query('not prior and g>=0')
for k,sel in [('A',x.a),('B',x.near),('C',x.orig),('D',x.near&x.off)]:
 q=x[sel].copy();q['unit']=q.n*32+np.floor(q.nd) if k=='B' else q.anchor*32+np.floor(q.ro);q['val']=q.nc if k=='B' else q.co
 calc(q,k)
w=pd.read_csv('sectors.csv.gz').query('rad>=inner and rad<=outer').copy()
w['val']=1-2*(w.rad-w.inner)/(w.outer-w.inner);w['unit']=w.sec;calc(w,'wall')
pd.DataFrame(res).to_csv('references.csv',index=False)
