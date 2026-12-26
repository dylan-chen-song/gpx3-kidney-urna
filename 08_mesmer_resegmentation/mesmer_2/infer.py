from pathlib import Path
import csv,hashlib,sys,time
import numpy as np
from PIL import Image
sys.path.insert(0,'ort')
import onnxruntime as ort
def norm(x):
 x=x.astype('f')
 return (x-x.min())/max(1e-10,x.max()-x.min())
def prep(a):
 # antialiased 0.5 micron pixel input; truncate at 99.9th percentile
 a=np.asarray(Image.fromarray(a.astype('f')).resize((1024,1024),Image.Resampling.BILINEAR))
 a=norm(np.minimum(a,np.percentile(a,99.9)))
 # CLAHE: 128-pixel tiles, clip limit 1%, quantize to 14 bits
 z=(np.rint(a*16383)/65).astype('i4')
 hist=np.zeros((8,8,256),dtype='f')
 for i,j in np.ndindex(8,8):
  h=np.bincount(z[i*128:i*128+128,j*128:j*128+128].ravel(),minlength=256)
  h=np.minimum(h,163);n=16384-h.sum()
  while n>0:
   good=np.flatnonzero(h<163)
   if n<len(good):h[good[np.linspace(0,len(good)-1,int(n),dtype=int)]]+=1;break
   h[good]=np.minimum(163,h[good]+n//len(good));n=16384-h.sum()
  hist[i,j]=np.minimum(1,np.cumsum(h)/16384.)
 u=np.clip((np.arange(1024)-64)/128,0,7);lo=u.astype(int);hi=np.minimum(lo+1,7);p=u-lo
 out=np.zeros_like(a)
 for I,w in [(lo,1-p),(hi,p)]:
  for J,v in [(lo,1-p),(hi,p)]:out+=hist[I[:,None],J,z]*w[:,None]*v
 return norm(out)
def infer(f,S):
 v=np.load('source/'+f+'.npz')
 # Nuclear then membrane
 a=np.stack([prep(v[c]) for c in 'bg'],axis=-1)
 a=np.pad(a,((64,64),(64,64),(0,0)),mode='reflect')
 i=S.get_inputs()[0];first=i.shape[1]==2
 assert first or i.shape[-1]==2
 xx=np.arange(256);w=np.minimum(1,np.minimum(xx+1,256-xx)/48).astype('f')
 w=w[:,None]*w
 acc=np.zeros((1152,1152,4),'f');norms=np.zeros(acc.shape[:2],'f')
 positions=list(np.ndindex(6,6));step=1 if isinstance(i.shape[0],int) and i.shape[0]==1 else 4
 for offset in range(0,len(positions),step):
  pts=[(y*179,x*179) for y,x in positions[offset:offset+step]]
  b=np.stack([a[y:y+256,x:x+256] for y,x in pts]);b=b.transpose(0,3,1,2) if first else b
  heads=S.run(None,{i.name:np.ascontiguousarray(b,dtype='f')})
  heads=[h.transpose(0,2,3,1) if h.shape[1] in [1,3] else h for h in heads]
  assert [h.shape[-1] for h in heads]==[1,3,1,3]
  for l,(y,x) in enumerate(pts):
   acc[y:y+256,x:x+256]+=np.stack([h[l,:,:,k%2] for k,h in enumerate(heads)],axis=2)*w[:,:,None]
   norms[y:y+256,x:x+256]+=w
 sl=np.s_[64:1088,64:1088];assert np.min(norms[sl])>0
 return acc[sl]/norms[sl][:,:,None]
if __name__=='__main__':
 opt=ort.SessionOptions();opt.intra_op_num_threads=5;opt.inter_op_num_threads=1
 p=Path(sys.argv[1]);print(hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
 S=ort.InferenceSession(str(p),opt,providers=['CPUExecutionProvider'])
 folder=Path('heads');folder.mkdir(exist_ok=True)
 keys=sorted({r['FOV'] for r in csv.DictReader(open('regions.csv'))}-{'2A_010'})
 for k in keys:
  start=time.time();dest=folder/(k+'.npy')
  if dest.exists():continue
  for _ in range(450):
   src=Path('source')/(k+'.npz')
   if src.exists() and src.stat().st_size>72454200:break
   time.sleep(1)
  time.sleep(.15)
  arr=infer(k,S);np.save(dest,arr)
  print(k,round(time.time()-start,2),np.round(arr.mean(axis=(0,1)),3),flush=True)
