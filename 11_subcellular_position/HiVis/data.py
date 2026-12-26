import pandas as pd,numpy as np
from pathlib import Path
from collections import defaultdict
target=Path('input');target.mkdir(exist_ok=True)
test={}
local=[]
def submit(co,mode,sample,genes,matrix):
 assert matrix.shape==(2,len(genes))
 key=(co,mode,sample)
 assert key not in test
 test[key]=matrix
 np.savez_compressed(target/f'{co}--{mode}--{sample}.npz',genes=genes,X=matrix)
def adjust(co,mode,sample,a,b,x,y):
 # a,b total RNA in side 1 and 2; x,y focal RNA in those compartments
 valid=(a>0)&(b>0)&(x+y>0)&(a+b>x+y)
 a,b,x,y=[z[valid].astype(float) for z in [a,b,x,y]]
 n=a+b;m=x+y
 actual=x.sum();expect=(a*m/n).sum()
 denom=(y*(a-x)/n).sum();numer=(x*(b-y)/n).sum()
 local.append([co,mode,sample,len(n),int(m.sum()),actual,expect,100*(actual-expect)/m.sum() if m.sum() else np.nan,numer,denom])
for pkg in pd.read_csv('input.csv').pkg:
 f=Path('counts')/pkg
 z=np.load(f.with_suffix('.npz'));labs=pd.read_csv(f.with_suffix('.csv.gz'))
 G=z['genes'];by=z['counts'];n=z['cells'];co=pkg[0]
 assert labs.groupby('fov')['sample'].nunique().max()==1
 for sample,t in labs.groupby('sample'):
  u=by[t.fov.unique()].sum(axis=0)
  for name,j in [('All',u.sum(axis=2)),('PT',u[:,:,1])]:
   submit(co,'Cyto_Nuc_'+name,sample,G,j[:,[1,0]].T)
   if name=='PT':
    submit(co,'NonNuc_Nuc_PT',sample,G,np.stack([j[:,1]+j[:,2],j[:,0]]))
    v=n[t.index[t.pt==1]]
    adjust(co,'Cyto_Nuc_PT',sample,v[:,1,0],v[:,0,0],v[:,1,1],v[:,0,1])
S=pd.read_csv('screen.csv').set_index('cid')
G=pd.read_csv('panel.csv').gene.to_numpy(str);gp=list(G).index('GPX3')
A=pd.read_csv('anchors.csv.gz').query('g>=0').copy()
A['fov']=S.loc[A.cid,'fov'].values
A['slide']=A.fov.str[0].astype(int);A['field']=A.fov.str[-3:].astype(int)
A['comp']=-1
def key(f,l,x,y,g):
 return ((((f.astype('int64')*10000+l)*5000+x)*5000+y)*1000+g)
for i in range(1,5):
 z=np.load('counts/C%d.npz'%i);assert np.array_equal(G,z['genes'])
 f,l,x,y,g,c=np.load('counts/C%d_points.npy'%i).T
 t=A[(A.slide==i)&A.orig]
 select=np.isin(f,t.field.unique())
 h=key(f[select],l[select],x[select],y[select],g[select])
 kk=key(t.field.values,t.lab.values,t.x.values,t.y.values,t.g.values)
 q=pd.Series(c[select],index=h);duplicate=q[q.index.duplicated(keep=False)]
 conflicts=duplicate.groupby(level=0).nunique();bad=conflicts[conflicts>1].index
 j=q[~q.index.duplicated()].reindex(kk);print(i,'linked',j.notna().sum(),len(t),'ambiguous',j.index.isin(bad).sum(),flush=True)
 assert j.notna().mean()>.99
 j.loc[j.index.isin(bad)]=np.nan;A.loc[t.index,'comp']=j.fillna(-1).to_numpy(int)
del q,h
W=pd.read_csv('sectors.csv.gz').query('g>=0').copy()
W['frac']=(W.rad-W.inner)/(W.outer-W.inner)
W['co']=.5-W.frac
W['anchor']=W.sec
A['band']=np.floor(A.ro).astype(int)
A['radkey']=A.anchor*10+A.band
def direction(name,d,unit='anchor'):
 d=d.copy();d['sample']=S.loc[d.cid,'donor'].values;d['side']=(d.co<=0).astype('int64')
 d['isgp']=(d.g==gp).astype(int)
 for sample,t in d.groupby('sample'):
  mat=np.bincount(t.side*len(G)+t.g,minlength=2*len(G)).reshape(2,-1)
  submit('C',name,sample,G,mat)
  h=t.groupby(['cid',unit,'side']).agg(total=('g','size'),focal=('isgp','sum')).unstack(fill_value=0)
  adjust('C',name,sample,*[h[field].get(a,pd.Series(0,index=h.index)).values for field in ['total','focal'] for a in [0,1]])
 d.groupby(['sample','cid','side']).agg(total=('g','size'),gp=('isgp','sum')).to_csv('regions/'+name+'.csv')
 print(name,d.cid.nunique(),d['sample'].nunique(),len(d),d.isgp.sum(),flush=True)
Path('regions').mkdir(exist_ok=True)
core=A[~A.prior&A.orig];cyto=core[core.comp==1]
direction('Axis_cyto',cyto,'radkey')
direction('Axis_cyto_strict',cyto[cyto.strict],'radkey')
direction('Axis_cyto_old',A[A.prior&A.orig&(A.comp==1)],'radkey')
direction('Axis_assigned',core,'radkey')
direction('Axis_with_off',A[~A.prior&A.a],'radkey')
direction('Wall',W[W.frac.between(0,1)])
direction('Wall_trim',W[(W.rad>=W.inner+3)&(W.rad<=W.outer-3)])
direction('Wall_assigned',W[W.frac.between(0,1)&(W.off==0)])
pd.DataFrame(local,columns='cohort contrast sample strata gp_total observed1 expected1 excess_pp numerator denominator'.split()).to_csv('conditional.csv',index=False)
print(len(test))
