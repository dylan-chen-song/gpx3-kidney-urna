import csv,os,sys,json,base64
from pathlib import Path
from collections import defaultdict
import numpy as np,scipy.ndimage as nd
from concurrent.futures import ThreadPoolExecutor
root=Path(os.environ['ROOT']);w=Path(os.environ['W'])/'gdata'
u=.120280945;h=4*u
def read(s):return list(csv.DictReader(open(s)))
allf=defaultdict(list);don={q["FOV"]:q["sample"] for q in read('subjects.csv')}
old={q['FOV']:q['id'] for q in read('old1.csv')+read('old2.csv')}
for i,q in enumerate(read('candidates.csv'),1):allf[q['FOV']].append((i,q))
def run(f):
 a=np.load(w/(f+'_raw.npz'))
 def norm(m):
  lo,hi=np.percentile(m,[2,90]);return np.clip((m-lo)/(hi-lo),0,1.65).astype('f')
 g=nd.gaussian_filter(norm(a['g'].astype('f')),1.6);b=nd.gaussian_filter(norm(a['b'].astype('f')),1.4)
 low=nd.binary_opening(nd.binary_closing((g<.2)&(b<.22),iterations=3),iterations=4)
 lab,n=nd.label(low);z=np.zeros_like(lab,dtype='u2');meta={}
 for i,r in allf[f]:
  x,y=int(r['x']),int(r['y']);sl=np.s_[y-100:y+100,x-100:x+100]
  vals,c=np.unique(lab[sl],return_counts=True)
  for t in vals[(vals>0)&(c>=1250)]:
   p=nd.binary_fill_holes(lab[sl]==t)
   if p.sum()==int(r['area']) and p[100,100]:break
  else:raise ValueError((f,i))
  assert not z[sl][p].any()
  z[sl][p]=i;meta[i]=[i,f,don[f],old.get(f,''),x,y]
 dist,ix=nd.distance_transform_edt(z==0,return_indices=True);dist*=h
 near=z[tuple(ix)]
 a=np.load('nuc/'+f+'.npz');xy=np.stack([a['x'],a['y']],1);lab=np.arange(len(xy));pt=a['pt'].astype(bool)
 # nucleus center to smoothed closest dark region. no gene coordinates used
 rc=(xy[:,::-1]//4).astype(int);ij=tuple(rc.T);d=dist[ij];cid=near[ij]
 v=ix[:,*ij][::-1].T*4+1.5-xy;v/=np.maximum(.001,np.linalg.norm(v,axis=1))[:,None]
 vis=(lab>0)&(a['n']>=140)&a['center']&(~a['edge'].astype(bool))&(d>=2)&(d<=14)
 # nuclei with competitors on path to boundary are excluded if closer to boundary along same ray
 from scipy.spatial import cKDTree
 test=xy+v*np.maximum(d[:,None]-1,0)/u
 q=cKDTree(xy[1:]); l,j=q.query(test)
 front=(l*u>=d-3)
 vis &=front
 for i in meta:
  mm=vis&(cid==i);n=mm.sum();p=(mm&pt).sum();meta[i].extend([n,p,round(p/max(1,n),4),int((p>=3) and (2*p>=n))])
 np.savez_compressed('fields/'+f+'.npz',z=z,dist=np.minimum(255,np.rint(dist*10)).astype('u1'),near=np.where(dist<=24,near,0).astype('u2'),xy=xy,cid=cid,vis=vis,pt=pt,v=v,d=d)
 return list(meta.values())
if __name__=='__main__':
 with ThreadPoolExecutor(4) as ex:rr=[r for rs in ex.map(run,allf) for r in rs]
 with open('screen.csv','w') as o:
  c=csv.writer(o);c.writerow('cid fov donor prior_fov x4 y4 nuclei pt fraction pass'.split());c.writerows(sorted(rr))
