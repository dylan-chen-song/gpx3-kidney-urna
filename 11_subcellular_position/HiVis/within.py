from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,os
from pathlib import Path
root=Path(os.environ['ROOT'])/'gpx3_spatial_data'
def run(t):
 pkg,fn=t;f=next(root.glob('*/'+fn))
 z=np.load('counts/'+pkg+'.npz');l=pd.read_csv('counts/'+pkg+'.csv.gz')
 G=z['genes'];n=z['cells'];g=pd.Index(G)
 idx=pd.Index(l.fov*100000+l.id)
 good=(l.pt.values>0)&(n[:,0,0]>0)&(n[:,1,0]>0)
 parts=[]
 for a in pd.read_csv(f,usecols=['fov','cell_ID','target','CellComp'],keep_default_na=False,dtype={'target':'category','CellComp':'category'},chunksize=750000):
  i=idx.get_indexer(a.fov*100000+a.cell_ID);j=g.get_indexer(a.target);k=pd.Index(['Cytoplasm','Nuclear']).get_indexer(a.CellComp)
  sel=(i>=0)&(j>=0)&(k>=0)&good[i]
  parts.append(((i[sel]*len(g)+j[sel])*2+k[sel]).astype('i4'))
 u,ct=np.unique(np.concatenate(parts),return_counts=True)
 del parts
 if pkg=='W1':assert (ct%2==0).all();ct//=2
 assert ct.sum()==n[good,:2,0].sum()
 group,ix=np.unique(u//2,return_inverse=True);cell=group//len(g);gene=group%len(g)
 x=np.bincount(ix,weights=(u%2==0)*ct);y=np.bincount(ix,weights=(u%2==1)*ct)
 a=n[cell,1,0];b=n[cell,0,0];m=x+y;N=a+b
 assert np.all((x<=a)&(y<=b))
 v=N>m
 sample,code=np.unique(l['sample'].values,return_inverse=True);dim=(len(sample),len(g))
 tab=code[cell]*len(g)+gene
 def agg(vals):return np.bincount(tab[v],weights=vals[v],minlength=np.prod(dim)).reshape(dim).ravel()
 d=pd.DataFrame(dict(cohort=pkg[0],sample=np.repeat(sample,len(g)),gene=np.tile(G,len(sample)),cells=agg(np.ones(len(x))),spots=agg(m),cyto=agg(x),expected=agg(m*a/N),numerator=agg(x*(b-y)/N),denominator=agg(y*(a-x)/N)))
 print(pkg,len(group),flush=True)
 return d
s=pd.read_csv('input.csv')
with ThreadPoolExecutor(4) as e:r=pd.concat(list(e.map(run,zip(s.pkg,s.rawfile))),ignore_index=True)
p=r.groupby(['cohort','gene']).sum(numeric_only=True).reset_index()
for d in (r,p):
 d['excess_pp']=100*(d.cyto-d.expected)/d.spots;d['MH_OR']=d.numerator/d.denominator
for threshold in [100,1000,10000]:
 m=p.spots>=threshold;p['rank_excess_'+str(threshold)]=p.excess_pp.where(m).groupby(p.cohort).rank(ascending=False,method='min')
 p['rank_OR_'+str(threshold)]=p.MH_OR.where(m).groupby(p.cohort).rank(ascending=False,method='min')
 p['eligible_'+str(threshold)]=m.groupby(p.cohort).transform('sum')
q=pd.read_csv('conditional.csv');j=q[q.contrast=='Cyto_Nuc_PT'].merge(r[r.gene=='GPX3'],on=['cohort','sample'])
assert len(j)==31 and np.allclose(j.excess_pp_x,j.excess_pp_y) and np.allclose(j.gp_total,j.spots)
r.to_csv('within_by_sample.csv.gz',index=False);p.to_csv('within_panel.csv',index=False)
print(p[p.gene.isin(['GPX3','IGFBP7'])].round(4).to_string(index=False),flush=True)
