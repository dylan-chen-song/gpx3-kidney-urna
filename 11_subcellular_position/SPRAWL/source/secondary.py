from pathlib import Path
import pandas as pd,numpy as np,os,math
root=Path(os.environ['ROOT'])/'gpx3_spatial_data'
C=pd.read_csv(next(root.glob('C*/*processed_metadata*')),usecols=['cell_ID','fovAnnotation','cell_types_full'])
C[['pkg','fov','id']]=C.cell_ID.str.split('_',expand=True).iloc[:,1:]
C.pkg='C'+C.pkg;C['pt']=C.cell_types_full.str.contains('proximal tubule',case=False,na=False).astype(int)
C=C.rename(columns=dict(fovAnnotation='sample',cell_types_full='sub'))
M=pd.concat([C,pd.read_csv('E.csv'),pd.read_csv('W.csv')],ignore_index=True)
M[['fov','id']]=M[['fov','id']].astype(int)
groups=M.groupby(['pkg','fov']);l=[];h=[];w=[]
for path in Path('files').read_text().splitlines():
 pkg,f=path.split('/');f=int(f);co=pkg[0]
 labs=groups.get_group((pkg,f));sample=labs['sample'].iloc[0]
 genes=Path('cache',pkg,'genes.txt').read_text().splitlines()
 g=genes.index('GPX3')
 r=np.fromfile('stats/'+path+'.bin','i,i,i,i,f,f,f,f,f,f,f')
 n=max(r['f0'].max(),labs.id.max())+1
 gp=r[r['f1']==g];ids=gp['f0'];pt=np.zeros(n,bool);pt[labs.id]=labs.pt.astype(bool);pt=pt[ids]
 if co=='W':
  tx=np.fromfile('cache/'+path+'.tx','d,d,i,i')
  u,c=np.unique(tx['f2'][tx['f3']==g],return_counts=True)
  assert not np.any(c%2)
  w.append(pd.DataFrame(dict(fov=f,id=u,gp=c//2)))
 for scope,mask in [('PT',pt),('All',np.ones(len(pt),bool))]:
  for lo,hi in [(1,1),(2,4),(5,9),(10,99999999)]:
   mm=mask&(gp['f2']>=lo)&(gp['f2']<=hi)
   h.append([co,scope,sample,lo,mm.sum(),gp['f4'][mm].sum(dtype=float)])
 for name in ['IGFBP7','IGFBP5','DCN','LUM','RGS5','LRP2','SLC5A2','SLC5A12']:
  if name not in genes:continue
  q=r[r['f1']==genes.index(name)];a=np.full(n,np.nan);a[q['f0']]=q['f4'];a=a[ids]
  for scope,mask in [('PT',pt),('All',np.ones(len(pt),bool))]:
   mm=mask&np.isfinite(a)
   l.append([co,scope,sample,name,mm.sum(),gp['f4'][mm].sum(dtype=float),a[mm].sum()])
u=pd.DataFrame(h,columns='cohort scope sample GPX3_min cells sum'.split()).groupby(['cohort','scope','GPX3_min']).sum(numeric_only=True);u['mean']=u['sum']/u.cells
u.to_csv('abundance.csv');print(u.xs('PT',level=1).round(4).to_string())
p=pd.DataFrame(l,columns='cohort scope sample comparator cells GPX3_sum comparator_sum'.split()).groupby(['cohort','scope','comparator','sample']).sum()
p['delta']=(p.GPX3_sum-p.comparator_sum)/p.cells
p.to_csv('paired_by_sample.csv')
v=p.groupby(['cohort','scope','comparator']).agg(cells=('cells','sum'),GPX3_sum=('GPX3_sum','sum'),other=('comparator_sum','sum'),samples=('delta','count'),positive=('delta',lambda x:sum(x>0)))
v['delta']=(v.GPX3_sum-v.other)/v.cells
v.to_csv('paired.csv');print(v.xs('IGFBP7',level=2).round(4).to_string())
q=pd.read_csv(next(root.glob('W*/*exprMat*')),usecols=['fov','cell_ID','GPX3']).rename(columns={'cell_ID':'id'})
t=pd.concat(w).merge(q,on=['fov','id'],how='outer').fillna(0)
t=t[(t.id>0)&(t.GPX3!=t.gp)]
b=t.merge(M[M.pkg=='W1'][['fov','id','sub']],on=['fov','id'],how='left')
print('unmatched count',len(b),b.gp.sum(),b.GPX3.sum(),b['sub'].isna().sum())
b.to_csv('W1_matrix_discrepancies.csv',index=False)
