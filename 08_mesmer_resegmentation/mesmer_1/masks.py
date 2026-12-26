from pathlib import Path
import numpy as np, scipy.ndimage as nd,ctypes,csv,sys,time
dll=ctypes.CDLL(str(Path('flood.dylib').resolve()))
dll.watershed.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_void_p,ctypes.c_float]
dll.watershed.restype=None
def segment(dist,inside,h=.075,t=.2):
 # h-maxima via morphological reconstruction by dilation
 dist=dist.astype('f');foot=np.fromfunction(lambda i,j:(i-2)**2+(j-2)**2<=4,(5,5))
 cur=dist-h-1e-6
 for k in range(512):
  nxt=np.minimum(nd.maximum_filter(cur,footprint=foot),dist)
  if np.array_equal(nxt,cur):break
  cur=nxt
 else:raise ValueError('reconstruction not converged')
 mk=nd.label((dist-cur>=h),np.ones((3,3)))[0].astype('i4',order='C')
 prob=nd.gaussian_filter(inside,2).astype('f',order='C')
 dll.watershed(*mk.shape,prob.ctypes.data,mk.ctypes.data,t)
 ct=np.bincount(mk.ravel());good=ct>=15;good[0]=False
 labels=(np.cumsum(good)*good)[mk].astype('u2')
 for k,sl in enumerate(nd.find_objects(labels),1):
  patch=labels[sl];mask=patch==k
  if mask.sum()<16: continue
  extra,n=nd.label(nd.binary_fill_holes(mask)&~mask)
  if n:
   counts=np.bincount(extra.ravel()); patch[(extra>0)&(counts[extra]<15)&(patch==0)]=k
 return labels
if __name__=='__main__':
 path=Path('labels');path.mkdir(exist_ok=True)
 keys=['2A_010']+sorted({r['FOV'] for r in csv.DictReader(open('regions.csv'))}-{'2A_010'})
 for key in keys:
  target=path/(key+'.npy')
  if target.exists():continue
  src=Path('heads')/(key+'.npy')
  for _ in range(30):
   if src.exists() and src.stat().st_size>=16777216+128:break
   time.sleep(1)
  arr=np.load(src);a=segment(arr[:,:,0],arr[:,:,1]);b=segment(arr[:,:,2],arr[:,:,3],.10)
  np.save(target,a);np.save(path/(key+'_nuc.npy'),b)
  print(key,a.max(),b.max(),(a>0).mean(),(b>0).mean(),flush=True)
