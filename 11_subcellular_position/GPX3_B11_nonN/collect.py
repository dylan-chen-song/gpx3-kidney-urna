"""Create small inputs from original CosMx tx files and HiVis caches."""
import os,pandas as pd,numpy as np
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(os.environ['ROOT'])
names=['Slide1A','Slide2A','Slide3A','Slide4A','Biopsy_1-3','Biopsy_4-6','Biopsy_7-9','Nephrectomy1-4','MTB1']
s=pd.read_csv('inputs/files.csv');s['name']=names
def collect(row):
 z=np.load(root/'hivis_work'/'counts'/(row.pkg+'.npz'))
 genes=pd.Index(z['genes']);g=len(genes)
 assert list(z['comp'])==['Nuclear','Cytoplasm','Membrane','None']
 ct=z['counts'].sum(axis=0)
 assert not ct[:,3,:].any()
 o=pd.DataFrame(dict(pkg=row.name,code=row.pkg,gene=genes))
 for scope,n in [('linked',ct.sum(axis=2)),('PT',ct[:,:,1])]:
  for k,x in enumerate(['nuc','cyto','mem']):o[scope+'_'+x]=n[:,k]
 path=next((root/'gpx3_spatial_data').glob('*/'+row.rawfile))
 raw=np.zeros((g,5),dtype='int64')
 for t in pd.read_csv(path,chunksize=750000,keep_default_na=False,dtype={'target':'category','CellComp':'category'},usecols=['target','cell_ID','CellComp']):
  j=genes.get_indexer(t.target);sel=j>=0
  k=pd.Index(['Nuclear','Cytoplasm','Membrane']).get_indexer(t.CellComp)
  k=np.where(t.cell_ID.to_numpy()>0,np.where(k>=0,k,3),4)
  raw+=np.bincount(5*j[sel]+k[sel],minlength=g*5).reshape(g,5)
 if row.pkg=='W1':
  assert not (raw%2).any()
  raw//=2
 for k,x in enumerate(['nuc','cyto','mem','unknown','unassigned']):o['raw_'+x]=raw[:,k]
 assert np.all(raw[:,:3]>=ct[:,:3,:].sum(axis=2))
 print(row.pkg,raw.sum(axis=0),o[o.gene=='GPX3'].iloc[0].to_list(),flush=True)
 return o
with ThreadPoolExecutor(4) as pool: full=pd.concat(list(pool.map(collect,s.itertuples(index=False))))
full.to_csv('inputs/compartments.csv',index=False)
