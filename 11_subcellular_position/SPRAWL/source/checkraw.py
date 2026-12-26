import os,glob,numpy as np,pandas as pd
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
def run(item):
 p,file=item
 s=0;odd=0;near=0;tot=0;dups=0;differentz=0
 a=pd.read_csv(file,usecols=['fov','cell_ID','GPX3'])
 a=a[a.cell_ID>0].copy()
 raw=[]
 for f in Path('cache',p).glob('*.tx'):
  tx=np.fromfile(f,'d,d,i,i'); gp=Path(f.parent,'genes.txt').read_text().splitlines().index('GPX3')
  ix=tx['f2'][tx['f3']==gp]; u=np.bincount(ix)
  raw.append(pd.DataFrame({'fov':int(f.stem),'cell_ID':np.arange(len(u)),'ct':u}))
 v=a.merge(pd.concat(raw),on=['fov','cell_ID'],how='outer').fillna(0)
 print(p,'matrix',v.GPX3.sum(),'tx',v.ct.sum(),'diff_cells',sum(v.ct!=v.GPX3),'double_match',sum((2*v.GPX3==v.ct)&(v.ct>0)),sum(v.ct>0),flush=True)
 return [p,v.GPX3.sum(),v.ct.sum(),sum(v.ct!=v.GPX3),sum((2*v.GPX3==v.ct)&(v.ct>0)),sum(v.ct>0)]
with ThreadPoolExecutor(4) as ex:r=list(ex.map(run,zip(pd.read_csv('input.csv').pkg,sorted(glob.glob(os.environ['ROOT']+'/gpx3_spatial_data/*/*exprMat*gz')))))
pd.DataFrame(r,columns='pkg GPX3_matrix GPX3_tx discrepant_cells twice_matrix_cells gp_cells'.split()).to_csv('matrix_QC.csv',index=False)
