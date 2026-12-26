"""Read original transcript tables; floor coordinates, check against original mask export.
Usage: python tx.py project_dir work_dir
"""
import sys,base64,json
from pathlib import Path
import pandas as pd,numpy as np
from concurrent.futures import ThreadPoolExecutor
root=Path(sys.argv[1]);w=Path(sys.argv[2]);w.mkdir(exist_ok=True,parents=True)
a=root/'TubuleStudio'/'data'
genes='GPX3 SPP1 S100A6 PIEZO2 CD24 MTRNR2L1 IL11 MIF NEAT1 HSPB1 VTN LRP2 SLC5A2 SLC5A12'.split()
def read(sl):
 p=root/'gpx3_spatial_data'/'Calgary_GSE325587'/f'GSE325587_Run5830_Slide{sl}A_tx_file.csv.gz'
 stats=[];seen=set()
 for ch in pd.read_csv(p,usecols=['fov','cell_ID','target','x_local_px','y_local_px'],chunksize=750000):
  for i,d in ch.groupby('fov',sort=False):
   key=f'{sl}A_{int(i):03d}'
   neg=d.target.str.startswith('NegPrb'); good=(d.x_local_px>=0)&(d.x_local_px<4256)&(d.y_local_px>=0)&(d.y_local_px<4256)
   h=d[good&~neg];y=4255-np.floor(h.y_local_px).astype('i4').to_numpy(); x=np.floor(h.x_local_px).astype('i4').to_numpy()
   code=pd.Categorical(h.target,categories=genes).codes.copy();code[code<0]=len(genes)
   pair=np.frombuffer(base64.b64decode(json.loads('['+(a/(key+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
   assert pair[-1,0]==4256**2
   index=pair[np.searchsorted(pair[:,0],y*4256+x,side='right'),1]
   records=np.empty(len(code),dtype=[('x','<u2'),('y','<u2'),('code','u1'),('off','u1')])
   records['x']=x;records['y']=y;records['code']=code;records['off']=index==0
   stats.append([key,len(d),sum(neg),sum(~good&~neg),len(code),sum(code==0),sum(index==0),sum((index==0)!=(h.cell_ID.values==0)),sum(index!=h.cell_ID.values)])
   with (w/(key+'.bin')).open('ab' if key in seen else 'wb') as f:records.tofile(f)
   seen.add(key)
 out=pd.DataFrame(stats,columns='FOV raw neg oob bio gp off discord_off discord_id'.split()).groupby('FOV').sum()
 out.to_csv(w/f'check{sl}.csv')
 print(sl,len(out),out.sum().to_dict(),flush=True)
 return len(out)
with ThreadPoolExecutor(max_workers=3) as ex:assert sum(ex.map(read,[1,2,3,4]))==249

