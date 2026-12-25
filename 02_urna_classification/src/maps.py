from base import *
from signatures import partition
import scipy.ndimage as ndi,ctypes,pyarrow as pa
fn=ctypes.CDLL('./score.so').score;fn.restype=None
ptr=lambda x:ctypes.c_void_p(x.ctypes.data) if x is not None else ctypes.c_void_p(0)
def prepare(p,f,k):
 a=get(p,f);q=np.load(root/p/f'geom{f}.npz');h,w=map(int,q[f'shape{k}']);inside=np.unpackbits(q[f'grid{k}'],count=h*w).astype(bool)
 x,y=grid(p,a,k);b=y*w+x;b[a.e==2]=-1
 assert np.all((b[a.e!=2]>=0)&(b[a.e!=2]<h*w))
 return a,b,h,w,inside
def signature(p,mode,fold):
 tag=partition(p)+('_leiden' if mode=='legacy' and p[0]!='H' else '_main')+(f'_fold{fold}' if p=='W1' and fold>=0 else '')
 model=np.load(root/'references'/(tag+'.npz'))
 assert list(model['genes'])==genes(p)[1:ng[p]]
 return model['sig'],model['types']
def compute(p,a,b,h,w,k,bw,model,skip=-1,check=False,nt=6):
 g=np.ascontiguousarray(a.g);e=np.ascontiguousarray(a.e);fo=np.ascontiguousarray(a.fold)
 keep=(g>0)&(g<ng[p])&(e!=2)&(fo!=skip)
 avail=np.bincount(g[keep],minlength=ng[p])[1:]>0
 mat=model.copy();mat[~avail]=0;norm=np.linalg.norm(mat,axis=0);mat=mat[:,norm>0]/norm[norm>0]
 assert mat.shape[1]>0
 sig=np.zeros((len(avail),((mat.shape[1]+7)//8)*8),'f4');sig[:,:mat.shape[1]]=mat
 R=round(2*bw/k);K=np.zeros((2*R+1,)*2);K[R,R]=1;K=ndi.gaussian_filter(K,bw/k,radius=R).astype('f4')
 sim=np.full(h*w,np.nan,'f4');fl=np.full(h*w,5,'u1');cnt=np.zeros(h*w,'u2')
 total=np.empty(h*w,'i4');den=np.zeros(h*w,'f4') if check else None
 fn(len(b),ptr(b),ptr(g),ptr(e),ptr(fo),skip,ng[p],w,h,R,ptr(K),sig.shape[1],ptr(sig),nt,ptr(sim),ptr(fl),ptr(cnt),ptr(total),ptr(den))
 assert np.array_equal(np.bincount(b[keep],minlength=h*w),total)
 assert cnt.sum()==np.sum(keep&(e==0))
 return (sim,fl,cnt) if not check else (sim,fl,cnt,total,den,K,keep,avail,sig)
def packed(file,s,fl,cnt):
 tmp=P(str(file)+'.tmp')
 with open(tmp,'wb') as f:
  for x in (s,fl,cnt):
   buf=pa.compress(x,codec='zstd');f.write(len(buf).to_bytes(8,'little'));f.write(buf)
 tmp.replace(file)
def unpacked(file,n):
 with open(file,'rb') as f:
  for t in ['f4','u1','u2']:
   size=int.from_bytes(f.read(8),'little');yield np.frombuffer(pa.decompress(f.read(size),decompressed_size=np.dtype(t).itemsize*n,codec='zstd'),dtype=t)
def mpath(p,f,k,bw,skip,mode):return root/p/f'map_{f}_{k}_{bw:g}_{skip}_{mode}.zst'
def make(p,k,bw,skips,mode='main',nt=6):
 models={s:signature(p,mode,s)[0] for s in skips}
 start=time.time()
 for f in fieldlist(p):
  missing=[s for s in skips if not mpath(p,f,k,bw,s,mode).exists()]
  if not missing:continue
  a,b,h,w,inside=prepare(p,f,k)
  for s in missing:
   sim,fl,cnt=compute(p,a,b,h,w,k,bw,models[s],s,nt=nt)
   packed(mpath(p,f,k,bw,s,mode),sim,fl,cnt)
   if f==0:log(p,k,bw,s,mode,h,w,round(time.time()-start,1))
 log('DONE',p,k,bw,mode,round(time.time()-start,1))
if __name__=='__main__':
 task=sys.argv[1]
 for p in sys.argv[2:] or pkgs:
  if task=='full':make(p,primary['bin'],primary['sigma'],[-1])
  if task=='oof':make(p,primary['bin'],primary['sigma'],range(cfg['folds']))
  if task=='sens':
   for k,bw in [(3,2),(5,2.5),(5,2)]:make(p,k,bw,[-1])
  if task=='legacy':make(p,legacy_cfg['bin'],legacy_cfg['sigma'],[-1],'legacy')
