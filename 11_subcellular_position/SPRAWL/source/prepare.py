from pathlib import Path
import pandas as pd,numpy as np,os,sys,json
from concurrent.futures import ThreadPoolExecutor
root=Path(os.environ['ROOT'])/'gpx3_spatial_data'
def run(item):
 pkg,f=item
 target=Path('cache')/pkg;target.mkdir(exist_ok=True,parents=True)
 poly=next(q for q in f.parent.glob('*polygons.csv.gz') if q.name[:-len('polygons.csv.gz')].rstrip('-_')==f.name[:-len('_tx_file.csv.gz')])
 print(pkg,poly.name,flush=True)
 genes={};nt=0;ctrl=0;off=0;goff=0;gt=0
 for k in pd.read_csv(f,usecols=['fov','cell_ID','x_local_px','y_local_px','target'],chunksize=550000,dtype={'target':'category'}):
  nt+=len(k);neg=k.target.str.startswith('NegPrb');ctrl+=int(neg.sum())
  un=k.cell_ID==0;off+=int((un&~neg).sum());goff+=int((un&(k.target=='GPX3')).sum());gt+=int((k.target=='GPX3').sum())
  a=k.loc[~un&~neg].copy()
  for g in k.target.cat.categories:
   if not g.startswith('NegPrb'):genes.setdefault(g,len(genes))
  a['gene']=a.target.astype(object).map(genes).astype(int)
  for i,v in a.groupby('fov'):
   b=np.empty(len(v),dtype=[('x','<f8'),('y','<f8'),('id','<i4'),('g','<i4')]);b['x']=v.x_local_px;b['y']=v.y_local_px;b['id']=v.cell_ID;b['g']=v.gene
   with (target/f'{i}.tx').open('ab') as stream:b.tofile(stream)
 (target/'genes.txt').write_text('\n'.join(genes)+'\n')
 for a in pd.read_csv(poly,usecols=['fov','cellID','x_local_px','y_local_px'],chunksize=550000):
  for i,v in a.groupby('fov'):
   b=np.empty(len(v),dtype=[('x','<f8'),('y','<f8'),('id','<i4'),('g','<i4')]);b['x']=v.x_local_px;b['y']=v.y_local_px;b['id']=v.cellID;b['g']=0
   with (target/f'{i}.poly').open('ab') as stream:b.tofile(stream)
 print(pkg,nt,ctrl,off,gt,goff,len(genes),flush=True)
 return [pkg,f.name,nt,ctrl,off,gt,goff,len(genes)]
files=sorted(root.glob('*/*tx_file.csv.gz'));assert len(files)==9
packs='C1 C2 C3 C4 E1 E2 E3 E4 W1'.split()
assert not Path('cache').exists()
with ThreadPoolExecutor(4) as ex:rows=list(ex.map(run,zip(packs,files)))
pd.DataFrame(rows,columns='pkg rawfile raw neg off gp gp_off genes'.split()).to_csv('input.csv',index=False)
