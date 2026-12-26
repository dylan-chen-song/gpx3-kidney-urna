import sys,os,csv,io,re,json,base64,tarfile
from pathlib import Path
from PIL import Image
import numpy as np
root=Path(os.environ['ROOT'])
def pairs(k):
 return np.frombuffer(base64.b64decode(json.loads('['+(root/'TubuleStudio/data'/(k+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
if __name__=='__main__':
 from concurrent.futures import ThreadPoolExecutor
 geo=root/'gpx3_spatial_data'/'Calgary_GSE325587'
 checks={}
 for r in csv.DictReader(open('nucjoined.csv')):
  k=f"{r['slide']}A_{int(r['fov']):03d}"
  checks.setdefault(k,{})[int(r['lab'])]=(int(r['nuc']),int(r['pt']=='True'),int(r['edge']=='True'))
 Path('nuc').mkdir(exist_ok=True)
 def run(sl):
  n=0
  with tarfile.open(geo/('GSE325587_CompartmentLabels_slide'+str(sl)+'A.tar.gz'),'r|gz',bufsize=1024*1024) as f:
   for t in f:
    j=re.search('/CompartmentLabels_F(\\d+).tif$',t.name)
    if not j:continue
    k=f'{sl}A_{int(j[1]):03d}'
    c=np.asarray(Image.open(io.BytesIO(f.extractfile(t).read())),dtype='uint8')
    pair=pairs(k);a=np.repeat(pair[:,1].astype('u2'),np.diff(np.r_[0,pair[:,0]])).reshape(4256,4256)
    y,x=np.nonzero(c==1);ids=a[y,x];m=max(checks[k])+1
    ct=np.bincount(ids,minlength=m)
    xx=np.bincount(ids,weights=x,minlength=m)/np.maximum(ct,1)
    yy=np.bincount(ids,weights=y,minlength=m)/np.maximum(ct,1)
    pt=np.zeros(m,int);edge=np.zeros(m,int)
    for l,(nn,p,e) in checks[k].items():
     assert nn==ct[l]
     pt[l]=p;edge[l]=e
    center=a[np.rint(yy).astype(int),np.rint(xx).astype(int)]==np.arange(m)
    np.savez('nuc/'+k+'.npz',x=xx,y=yy,n=ct,pt=pt,edge=edge,center=center)
    n+=1
  print(sl,n,flush=True)
 with ThreadPoolExecutor(3) as ex:list(ex.map(run,[2,1,3,4]))
