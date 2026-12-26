import numpy as np,pandas as pd,math
from pathlib import Path
S=pd.read_csv('screen.csv').set_index('cid')
G=pd.read_csv('panel.csv').gene.values
def save(x,n):x.to_csv(n+'.csv',index=False,float_format='%.8g')
def binomp(y):
 y=y[y!=0];n=len(y);k=min(sum(y>0),sum(y<0))
 return min(1.,2*sum(math.comb(n,j) for j in range(k+1))/2**n) if n else np.nan
rng=np.random.default_rng(197)
def stat(y):
 y=y.reset_index(drop=True);n=len(y)
 ret=dict(donors=n,regions=y.regions.sum(),n=y.num.sum(),positive=(y['diff']>0).sum(),t=y.t.mean(),ref=y.ref.mean(),diff=y['diff'].mean(),dcos=y.dcos.mean(),lo=np.nan,hi=np.nan,leave_min=np.nan,leave_max=np.nan,p_sign=binomp(y['diff']))
 if n>=4:
  a=y['diff'].values;lo,hi=np.percentile(rng.choice(a,(10000,n),replace=True).mean(axis=1),[2.5,97.5]);leave=(a.sum()-a)/(n-1)
  ret.update(lo=lo,hi=hi,leave_min=leave.min(),leave_max=leave.max())
 return ret
q=pd.read_csv('gp_by_region.csv')
res=[]
for name,v in q.groupby('mode',sort=False):
 for rmin in [1,5]:
  r=v[v.num>=rmin].copy()
  for weight in ['candidate','point']:
   cols=['t','ref','diff','dcos']
   if weight=='point':r[cols]=r[cols].multiply(r.num,axis=0)
   g=r.groupby('donor');y=g[cols].mean() if weight=='candidate' else g[cols].sum().div(g.num.sum(),axis=0)
   y['num']=g.num.sum();y['regions']=g.size()
   for m,h in [(1,1),(5,1),(10,1),(20,1),(20,3),(50,3)]:
    t=y[(y.num>=m)&(y.regions>=h)]
    res.append(dict(mode=name,weight=weight,per_region=rmin,per_donor=m,min_regions=h,**stat(t)))
save(pd.DataFrame(res),'sensitivity')
def full(file,out):
 df=pd.read_csv(file+'.csv')
 k=df[(df.num>=20)&(df.regions>=3)]
 rr=[]
 for (mode,gene),v in k.groupby(['mode','gene'],sort=False):
  rr.append(dict(mode=mode,gene=gene,**stat(v)))
 tab=pd.DataFrame(rr);tab['sufficient']=tab.donors>=8
 for mode,v in tab[tab.sufficient].groupby('mode'):
  ii=v.sort_values('p_sign').index
  z=tab.loc[ii,'p_sign'].values*len(ii)/np.arange(1,len(ii)+1)
  tab.loc[ii,'q_panel']=np.minimum(1,np.minimum.accumulate(z[::-1])[::-1])
 base=pd.MultiIndex.from_product([df['mode'].unique(),G],names=['mode','gene']).to_frame(index=False)
 y=base.merge(tab,how='left');save(y,out)
 print(out,tab.groupby('mode').sufficient.sum().to_dict())
full('bydonor','panel_support');full('gp_vs_each_donor','pair_support')
print('done')
