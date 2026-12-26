import pandas as pd,numpy as np,math
from pathlib import Path
S=pd.read_csv("screen.csv").set_index("cid")
G=pd.read_csv('panel.csv').gene.values;N=len(G);gp=list(G).index('GPX3');assert N==989
ten="SPP1 S100A6 PIEZO2 CD24 MTRNR2L1 IL11 MIF NEAT1 HSPB1 VTN".split()
pt='LRP2 SLC5A2 SLC5A12'.split();sim='HSPB1 MTRNR2L1 VTN'.split()
def frame(k):return pd.read_csv(k+'.csv.gz')
def save(q,name):q.to_csv(name+'.csv',index=False,float_format='%.7g')
x=frame('anchors');w=frame('sectors')
m=(~x.prior)&(x.g>=0)&x.orig
qc=[]
for group,L in [('ALL',m),('GPX3',m&(x.g==gp)),('other',m&(x.g!=gp))]:
 for start,stop in [(0,9),(0,2),(2,4),(4,6),(6,9)]:
  M=L&(x.ro>=start)&(x.ro<stop);V=M&x.near
  qc.append(dict(group=group,lower=start,upper=min(stop,8),C=M.sum(),Balso=V.sum(),retained=V.sum()/M.sum(),same_nuc=(x.lab[V]==x.n[V]).mean(),same_half=((x.co[V]>0)==(x.nc[V]>0)).mean(),mean_cos_delta=(x.nc[V]-x.co[V]).mean()))
save(pd.DataFrame(qc),'agreement')
out=[];direct=[];examples=[];area=[];donor=[];bycid=[];details=[]
def signp(y):
 y=y[y!=0];n=len(y);k=min(sum(y>0),sum(y<0))
 return min(1.,2*sum(math.comb(n,j) for j in range(k+1))/2**n) if n else np.nan
def summarize(p,name,bases,totals):
 # same weights for focal and expectation in each matched cell/radius; equal candidates, then donors
 p=p[p.num>0].copy()
 for col in ['t','ref','cos','rcos']:p[col]/=p.num
 p['diff']=100*(p.t-p.ref);p['dcos']=p.cos-p.rcos;p['donor']=S.loc[p.cid,'donor'].to_numpy()
 p['mode']=name
 cols=['t','ref','diff','cos','rcos','dcos']
 D=p.groupby(['g','donor'])[cols].mean().reset_index()
 D['mode']=name;D['gene']=G[D.g];D['num']=p.groupby(['g','donor']).num.sum().values;D['regions']=p.groupby(['g','donor']).size().values
 if bases=='panel':
  donor.append(D)
  bycid.append(p[p.g==gp])
 else:details.append(D)
 agg=D.groupby('g')[cols].mean();agg['n']=p.groupby('g').num.sum();agg['regions']=p.groupby('g').size();agg['donors']=D.groupby('g').size()
 agg['positive']=D[D['diff']>0].groupby('g').size().reindex(agg.index,fill_value=0)
 agg['p_sign']=D.groupby('g')['diff'].apply(lambda a:signp(a.values))
 agg=agg.reindex(range(N));agg['observed']=totals;agg['coverage']=agg.n/np.where(totals>0,totals,np.nan)
 for c in ['n','regions','donors','positive']:agg[c]=agg[c].fillna(0).astype(int)
 agg['eligible']=(agg.n>=200)&(agg.regions>=20)&(agg.donors>=8)
 agg['mode']=name;agg['gene']=G;agg['lo']=np.nan;agg['hi']=np.nan;agg['q_sign']=np.nan
 ii=agg[agg.eligible].sort_values('p_sign').index
 if len(ii):
  z=agg.loc[ii,'p_sign'].values*len(ii)/np.arange(1,len(ii)+1)
  agg.loc[ii,'q_sign']=np.minimum(1,np.minimum.accumulate(z[::-1])[::-1])
 rng=np.random.default_rng(812)
 for k,y in D[D.g.isin([gp]+[list(G).index(i) for i in ten+pt])].groupby('g')['diff']:
  if len(y)>=4:agg.loc[k,['lo','hi']]=np.percentile(rng.choice(y.values,(10000,len(y))).mean(axis=1),[2.5,97.5])
 if bases=='panel':
  out.append(agg)
  print(name,agg.loc[gp,['observed','n','regions','donors','positive','t','ref','diff','lo','hi','dcos','p_sign']].round(6).to_dict(),flush=True)
 else:direct.append(agg)
def tab(d,idx,cos):
 # sum by candidate+stratum+gene
 key=np.stack([d.cid.values,idx,d.g.values],axis=1)
 u,k=np.unique(key,axis=0,return_inverse=True)
 return pd.DataFrame(dict(cid=u[:,0],s=u[:,1],g=u[:,2],n=np.bincount(k),t=np.bincount(k,weights=cos>0),c=np.bincount(k,weights=cos)))
def calc(name,d,idx,cs,panel=True,dirs=True):
 q=tab(d,idx,cs)
 a=q[q.g>=0].copy();totals=a.groupby('g').n.sum().reindex(range(N),fill_value=0).values
 if panel:
  alln=a.groupby(['cid','s'])[['n','t','c']].transform('sum')
  b=alln-a[['n','t','c']];sel=b.n>=3
  def mat(a,b,sel):
   h=pd.DataFrame(dict(g=a.g,cid=a.cid,num=a.n,t=a.t,cos=a.c,ref=a.n*b.t/b.n,rcos=a.n*b.c/b.n))
   return h[sel].groupby(['g','cid'],as_index=False).sum()
  p=mat(a,b,sel)
  summarize(p,name,'panel',totals)
  ar=q[q.g<0].set_index(['cid','s'])[['n','t','c']]
  v=a[a.g==gp];b=ar.reindex(pd.MultiIndex.from_frame(v[['cid','s']])).set_axis(v.index)
  h=mat(v,b,b.n>=3)
  if len(h):
   h['donor']=S.loc[h.cid,'donor'].values
   r=h.assign(obs=h.t/h.num,exp=h.ref/h.num).groupby('donor')[['obs','exp']].mean()
   area.append(dict(mode=name,n=h.num.sum(),donors=len(r),regions=len(h),observed=r.obs.mean(),area_ref=r.exp.mean(),diff=100*(r.obs-r.exp).mean()))
 if dirs:
  # GPX3 as focal, individual comparator nonzero, symmetric geometry. One comparator per row.
  gg=a[a.g==gp].drop(columns='g')
  b=a[a.g!=gp]
  c=b.merge(gg,on=['cid','s'],suffixes=('_r',''))
  h=pd.DataFrame(dict(g=c.g,cid=c.cid,num=c.n,t=c.t,cos=c.c,ref=c.n*c.t_r/c.n_r,rcos=c.n*c.c_r/c.n_r))
  p=h.groupby(['g','cid'],as_index=False).sum()
  summarize(p,name,'direct',np.full(N,totals[gp]))
def nuc(name,m,step=1,kind='A',dirs=False):
 y=x.loc[m];C=y.nc if kind=='B' else (y.toctr if kind=='alt' else y.co)
 ss=(y.n if kind=='B' else y.anchor)*32+np.floor((y.nd if kind=='B' else y.ro)/step).astype(int)
 calc(name,y,ss.values,C.values,True,dirs)
M=~x.prior
for name,m in [('A',x.a),('B',x.near),('C',x.orig),('D',x.off&x.near)]:
 nuc(name,m&M,kind=name,dirs=True)
for name,m in [('A_old',x.prior),('A_30',M&x.sel),('A_pt80',M&x.strict),('A_6um',M&(x.ro<=6)),('A_edge2',M&(x.edge>2)),('A_sym',M&(x.ro<x.cn-.5)),('A_gap2',M&(~x.off|(x.gap>=2)))]:
 nuc(name,m&x.a)
nuc('A_half',M&x.a,.5);nuc('A_noRad',M&x.a,100);nuc('A_center',M&x.a,kind='alt')
for name,left,right in [('wall',0,0),('wall_trim',3,-3),('wall_narrow',0,-3),('wall_wide',0,3),('wall_inner',3,0),('wall_dark',-3,0)]:
 t=w[(w.rad>=w.inner+left)&(w.rad<=w.outer+right)].copy()
 pos=(t.rad-t.inner-left)/(t.outer+right-t.inner-left)
 calc(name,t,t.sec.values,(1-2*pos).values,True,name=='wall')
 if name=='wall':
  t['bin']=np.minimum(9,(pos*10).astype(int))
  t['what']=np.where(t.g==gp,'GPX3',np.where(t.g<0,'area','other'))
  save(t.groupby(['cid','bin','what']).size().unstack(fill_value=0).reset_index(),'wall_bins')
for items,file in [(out,'all_genes'),(direct,'gp_vs_each'),(donor,'bydonor'),(details,'gp_vs_each_donor'),(bycid,'gp_by_region')]:
 save(pd.concat(items),file)
save(pd.DataFrame(area),'area')
