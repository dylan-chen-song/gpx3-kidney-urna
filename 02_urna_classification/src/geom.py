from base import *
import ctypes
ptr=lambda a:ctypes.c_void_p(a.ctypes.data)
def make(p):
 d=root/p
 for f in fieldlist(p):
  if (d/f'geom{f}.npz').exists():continue
  data={}
  if p[0]=='H':
   q=np.load(d/'polys.npz');v=np.ascontiguousarray(q['xy'],dtype='f8');off=q['cuts'];fn=ctypes.CDLL('./geom.so').raster;fn.restype=None
   a=get(p,0);mx=max(v[:,0].max(),a.x.max());my=max(v[:,1].max(),a.y.max())
   assert min(a.x.min(),a.y.min())>=0
  else:
   q=np.load(d/f'mask{f}.npz');h,w=q['shape'];mask=np.unpackbits(q['mask'],count=h*w).reshape(h,w)
  for k in (3,5):
   if p[0]=='H':
    ny,nx=int(my/k)+1,int(mx/k)+1
    inside=np.zeros((ny,nx),'u1')
    fn(ptr(v),ptr(off),len(off)-1,k,nx,ny,ptr(inside))
   else:
    ny,nx=int((h-1)*PX/k)+1,int((w-1)*PX/k)+1
    r=((np.arange(ny)+.5)*k/PX).astype(int);c=((np.arange(nx)+.5)*k/PX).astype(int)
    inside=np.zeros((ny,nx),'u1');inside[:(r<h).sum(),:(c<w).sum()]=mask[np.ix_(r[r<h],c[c<w])]
   data[f'grid{k}']=np.packbits(inside);data[f'shape{k}']=inside.shape
  save(d/f'geom{f}.npz',**data)
 log('ready',p)
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(3) as ex:list(ex.map(make,pkgs))
