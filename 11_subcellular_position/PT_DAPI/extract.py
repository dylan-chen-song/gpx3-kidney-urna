import numpy as np,csv,json,base64
from pathlib import Path
from scipy.ndimage import distance_transform_edt
from concurrent.futures import ThreadPoolExecutor
import sys
w=Path(sys.argv[1]);a=Path('TubuleStudio/data')
fields=list(csv.DictReader(open(w/'field_qc.csv')))
genes='GPX3 SPP1 S100A6 PIEZO2 CD24 MTRNR2L1 IL11 MIF NEAT1 HSPB1 VTN LRP2 SLC5A2 SLC5A12'.split()
def run(r):
 k=r['FOV'];p=w
 z=np.fromfile(p/(k+'.bin'),dtype=[('x','<u2'),('y','<u2'),('code','u1'),('off','u1')])
 z=z[(z['code']<14)&(z['off']==0)]
 pair=np.frombuffer(base64.b64decode(json.loads('['+(a/(k+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
 def lookup(index):return pair[np.searchsorted(pair[:,0],index,side='right'),1]
 pos=np.arange(4256);edge=np.unique(lookup(np.r_[pos,pos+4255*4256,pos*4256,pos*4256+4255]))
 label=lookup(z['y'].astype('i4')*4256+z['x'])
 assert (label>0).all()
 g=z['code']
 n=np.bincount(14*label+g,minlength=int(14*(label.max()+1))).reshape(-1,14)
 valid=(n[:,0]>0)&((n[:,11:14]>0).sum(axis=1)>=2)&~np.isin(np.arange(len(n)),edge)
 if not valid.any():return []
 b=np.load(p/(k+'_raw.npz'))['b'];ds=distance_transform_edt(b<=float(r['DAPI_Otsu']))
 d=np.rint(ds[z['y']//4,z['x']//4]**2).astype(int)
 result=[]
 for lab in np.flatnonzero(valid):
  l=label==lab;gene=g[l];dd=d[l]
  GP=dd[gene==0]
  for j in np.flatnonzero(n[lab,1:])+1:
   R=dd[gene==j]
   def comp(x,y):
    if len(x)*len(y)==0:return [np.nan]*3
    return [(np.sign(x[:,None]-y).mean()+1)/2,(x>36).mean(),(y>36).mean()]
   result.append([k,lab,genes[j],len(GP),len(R),*comp(GP,R),np.mean(GP==0),np.mean(R==0),*comp(GP[GP>0],R[R>0])])
 return result
with open(sys.argv[2],'w') as file:
 out=csv.writer(file);out.writerow('FOV,cell,gene,nGP,nR,au,gp,ref,bluegp,blueref,auPos,gpPos,refPos'.split(','))
 with ThreadPoolExecutor(max_workers=4) as ex:
  for lines in ex.map(run,fields):out.writerows(lines)
