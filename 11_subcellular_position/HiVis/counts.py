import os,pandas as pd,numpy as np,time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(os.environ['ROOT'])/'gpx3_spatial_data'
out=Path('counts');out.mkdir(exist_ok=True)
C=pd.read_csv(next(root.glob('C*/*processed_metadata*')),usecols=['cell_ID','fovAnnotation','cell_types_full'])
C[['pkg','fov','id']]=C.cell_ID.str.split('_',expand=True).iloc[:,1:]
C.pkg='C'+C.pkg;C['pt']=C.cell_types_full.str.contains('proximal tubule',case=False,na=False).astype(int)
C=C.rename(columns=dict(fovAnnotation='sample',cell_types_full='sub'))
sources=pd.read_csv('input.csv')
def run(it):
 pkg,fn=it
 if pkg[0]!='C':assert Path(pkg[0]+'.csv').exists()
 m=C if pkg[0]=='C' else pd.read_csv(pkg[0]+'.csv')
 labs=m.loc[m.pkg==pkg].copy().reset_index(drop=True)
 labs[['fov','id']]=labs[['fov','id']].astype(int)
 f=next(root.glob('*/'+fn))
 genes=sorted([s for s in pd.read_csv(f.parent/f.name.replace('_tx_file','_exprMat_file').replace('Nephrectomy1','Nephrectomy_1'),nrows=0).columns[2:] if not s.startswith(('Negative','SystemControl','NegPrb'))])
 G=len(genes);J=genes.index('GPX3')
 lookup=pd.Index(genes)
 idx=pd.Index(labs.fov*100000+labs.id)
 assert idx.is_unique and labs.id.max()<100000
 comp=pd.Index(['Nuclear','Cytoplasm','Membrane','None'])
 byf=np.zeros((labs.fov.max()+1,G,4,2),dtype='int64')
 n=np.zeros((len(idx),4,2),dtype='int64')
 pt=labs.pt.to_numpy()
 raw=off=un=ctrl=0
 cols=['fov','cell_ID','CellComp','target']
 if pkg[0]=='C':cols+=['x_local_px','y_local_px']
 points=[]
 for a in pd.read_csv(f,usecols=cols,keep_default_na=False,dtype={'target':'category','CellComp':'category'},chunksize=650000):
  raw+=len(a);g=lookup.get_indexer(a.target);ctrl+=np.sum(g<0)
  off+=np.sum((g>=0)&(a.cell_ID.values==0))
  i=idx.get_indexer(a.fov*100000+a.cell_ID)
  un+=np.sum((g>=0)&(a.cell_ID.values>0)&(i<0))
  sel=(i>=0)&(g>=0);k=comp.get_indexer(a.CellComp)[sel]
  if not len(k): continue
  assert k.min()>=0
  i=i[sel];g=g[sel];fov=a.fov.values[sel];p=pt[i]
  np.add.at(byf,(fov,g,k,p),1);np.add.at(n,(i,k,0),1)
  gp=g==J;np.add.at(n,(i[gp],k[gp],1),1)
  if pkg[0]=='C':
   b=p==1
   points.append(np.stack([fov[b],a.cell_ID.values[sel][b],a.x_local_px.values[sel][b].astype(int),4255-a.y_local_px.values[sel][b].astype(int),g[b],k[b]],1).astype('i2'))
 if pkg[0]=='C':np.save(out/(pkg+'_points.npy'),np.concatenate(points))
 if pkg=='W1':
  assert not (n%2).any() and not (byf%2).any()
  n//=2;byf//=2
 assert np.array_equal(n[:,:,0].sum(axis=0),byf.sum(axis=(0,1,3)))
 assert np.array_equal(n[:,:,1].sum(axis=0),byf[:,J].sum(axis=(0,2)))
 assert not n[:,3,0].sum()
 np.savez_compressed(out/(pkg+'.npz'),counts=byf,cells=n,genes=genes,comp=comp.to_numpy(str))
 labs[['pkg','fov','id','sample','pt','sub']].to_csv(out/(pkg+'.csv.gz'),index=False)
 print(pkg,raw,ctrl,off,un,len(labs),G,n[:,:,0].sum(axis=0),n[:,:,1].sum(axis=0),flush=True)
 return [pkg,raw,ctrl,off,un,len(labs),G,*n[:,:,0].sum(axis=0),*n[:,:,1].sum(axis=0)]
with ThreadPoolExecutor(4) as ex: rows=list(ex.map(run,zip(sources.pkg,sources.rawfile)))
pd.DataFrame(rows,columns='pkg raw controls unassigned unlinked cells genes Nuclear Cytoplasm Membrane None gpN gpC gpM gpNone'.split()).to_csv('counts_QC.csv',index=False)
