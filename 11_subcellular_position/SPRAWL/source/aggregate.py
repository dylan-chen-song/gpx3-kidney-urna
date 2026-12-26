import pandas as pd,numpy as np, os,glob,math
from pathlib import Path
root=Path(os.environ["ROOT"])/'gpx3_spatial_data'
inp=pd.read_csv('input.csv')
C=pd.read_csv(next(root.glob('C*/*processed_metadata*')),usecols=['cell_ID','Area','fovAnnotation','cell_types_full'])
C[['pkg','fov','id']]=C.cell_ID.str.split('_',expand=True).iloc[:,1:]
C.pkg='C'+C.pkg;C['pt']=C.cell_types_full.str.contains('proximal tubule',case=False,na=False).astype(int)
C=C.rename(columns=dict(Area='area',fovAnnotation='sample',cell_types_full='sub'))
M=pd.concat([C,pd.read_csv('E.csv'),pd.read_csv('W.csv')],ignore_index=True)
M[['fov','id']]=M[['fov','id']].astype(int)
assert not M.duplicated(['pkg','fov','id']).any()
for pkg,f in zip(inp.pkg,sorted(root.glob('*/*_metadata_file.csv.gz'))):
 m=M[M.pkg==pkg];raw=pd.read_csv(f,usecols=['cell_ID','fov','Area']).rename(columns={'cell_ID':'id'})
 v=m.merge(raw,on=['fov','id'])
 print(pkg,len(m),len(v),sum(v.area==v.Area),m.pt.sum(),flush=True)
 assert len(v)==len(m) and (v.Area==v.area).all()
assert M.groupby(['pkg','fov'])['sample'].nunique().max()==1
groups=M.groupby(['pkg','fov'])
metrics=['Peripheral','Central','Radial','Punctate']
dtype='i,i,i,i,f,f,f,f,f,f,f'
totals={};fovrows=[];qc=[];subsets=[]
for path in Path('files').read_text().splitlines():
 pkg,f=path.split('/');f=int(f);co=pkg[0]
 labs=groups.get_group((pkg,f));sample=labs['sample'].iloc[0]
 genes=Path('cache',pkg,'genes.txt').read_text().splitlines()
 G=len(genes);gp=genes.index('GPX3')
 assert genes==Path("cache",co+"1","genes.txt").read_text().splitlines()
 rec=np.fromfile('stats/'+path+'.bin',dtype)
 ids,g,m,n,p,c,v,r,d,rm,dm=[rec['f'+str(i)] for i in range(11)]
 ix=np.zeros(max(labs.id.max(),ids.max())+1,int)
 ix[labs.id]=1+labs.pt.to_numpy()
 h=ix[ids];sel=g==gp
 u=np.unique(ids)
 q=list(map(int,Path('stats/'+path+'.qc').read_text().strip().split(',')[1:]))
 assert len(u)==q[9] and len(rec)==q[-1] and sum(m[sel])==q[7] and m.sum()==q[5]
 qc.append([pkg,f,sample]+q+[sum(ix[u]>0),sum(ix[u]==2)])
 z=pd.DataFrame({'id':ids[sel],'m':m[sel],'n':n[sel],'p':p[sel],'c':c[sel],'r':r[sel],'d':d[sel]})
 z=z.merge(labs[['id','sub']],on='id',how='left');z['sub']=z['sub'].fillna('Unclassified');z['pkg']=pkg
 subsets.append(z.groupby(['pkg','sub']).agg(cells=('p','size'),gp=('m','sum'),per_sum=('p','sum'),cen_sum=('c','sum'),paircells=('r','count'),rad_sum=('r','sum'),pun_sum=('d','sum')).reset_index())
 for scope,mask in [('All',np.ones(len(rec),bool)),('PT',h==2)]:
  keys=[('package',pkg,scope),('cohort',co,scope),('sample',sample,scope)]
  for k in keys:
   if k not in totals:totals[k]=np.zeros((4,G,6))
  agg=np.zeros((4,G,6))
  for a,b in [(0,mask),(2,mask&np.isfinite(r))]:
   gg=g[b]
   def count(w=None):return np.bincount(gg,weights=None if w is None else w[b],minlength=G)
   nn=count(); mm=count(m);vv=count(v) if a==0 else nn*1002/3000
   for j in [a,a+1]:
    x=[p,c,r,d][j];xs=count(x)
    mid=xs if a==0 else count([rm,dm][j-2])
    agg[j]=np.stack([nn,mm,xs,vv,mid,count(x*x)],axis=1)
    if nn[gp]>0:fovrows.append([pkg,f,sample,scope,metrics[j],int(nn[gp]),int(mm[gp]),xs[gp]/nn[gp],mid[gp]/nn[gp]])
  for k in keys:totals[k]+=agg
pd.DataFrame(qc,columns='pkg fov sample assigned extra_controls edge_removed low_removed unmatched kept in_polygon GPX3_kept GPX3_in_polygon eligible_cells pair_cells records linked_cells PT_cells'.split()).to_csv('QC.csv',index=False)
pd.DataFrame(fovrows,columns='pkg fov sample scope metric cells spots mean midtie'.split()).to_csv('GPX3_FOV.csv',index=False)
s=pd.concat(subsets).groupby(['pkg','sub']).sum()
s['Peripheral']=s.per_sum/s.cells;s['Central']=s.cen_sum/s.cells;s['Radial']=s.rad_sum/s.paircells;s['Punctate']=s.pun_sum/s.paircells
s.drop(columns=['per_sum','cen_sum','rad_sum','pun_sum']).to_csv('GPX3_subtypes.csv')
def logp(z):
 x=abs(z)
 if x<35:return math.log10(math.erfc(x/math.sqrt(2)))
 return (-x*x/2+math.log(math.sqrt(2/math.pi)/x)+math.log(1-x**-2+3*x**-4-15*x**-6))/math.log(10)
tables=[]
for (level,name,scope),arr in totals.items():
 co=name[0] if level!='sample' else ('W' if name=='W_block' else 'E' if name.startswith(('Nephr','Biopsy')) else 'C')
 genes=Path('cache',co+'1','genes.txt').read_text().splitlines()
 # different packages have distinct gene order; indexed to cohort order during accumulation
 if level=='package':genes=Path('cache',name,'genes.txt').read_text().splitlines()
 for j,A in enumerate(arr):
  idx=A[:,0]>0
  N,S,X,V,Y,Q=A[idx].T
  df=pd.DataFrame(dict(cohort=co,level=level,unit=name,scope=scope,metric=metrics[j],gene=np.array(genes)[idx],cells=N.astype(int),spots=S.astype(int),mean=X/N,midtie=Y/N,z=X/np.sqrt(V)))
  lp=np.array([logp(x) for x in df.z]);order=np.argsort(lp)
  lq=np.zeros(len(lp));lq[order]=np.minimum.accumulate((lp[order]+np.log10(len(lp)/np.arange(1,len(lp)+1)))[::-1])[::-1]
  df['neglog10p']=-lp;df['neglog10q']=-lq;df['p']=10.**lp;df['BH_q']=10.**lq
  df.loc[lp< -307,'p']=np.nan;df.loc[lq< -307,'BH_q']=np.nan
  high=df.cells>=100
  df['n100']=high.sum();df['rank_desc100']=df['mean'].where(high).rank(ascending=False,method='min')
  df['rank_asc100']=df['mean'].where(high).rank(method='min')
  df['positive_FDR05_n100']=sum(high&(df['mean']>0)&(lq<math.log10(.05)))
  tables.append(df)
a=pd.concat(tables,ignore_index=True)
a[a.gene=='GPX3'].to_csv('GPX3_summary.csv',index=False,float_format='%.10g')
a[a.level!='sample'].to_csv('All_genes.csv',index=False,float_format='%.10g')
a[a.level=='sample'].to_csv('All_samples.csv.gz',index=False,float_format='%.10g')
print(a[(a.gene=='GPX3')&(a.level=='cohort')].iloc[:,:19].round(4).to_string(index=False))
