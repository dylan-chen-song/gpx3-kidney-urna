from train import *
import ctypes,scipy.ndimage as ndi,pyarrow as pa
fn=ctypes.CDLL('./score.so').score;fn.restype=None
ptr=lambda a:ctypes.c_void_p(a.ctypes.data) if a is not None else ctypes.c_void_p(0)
def unpacked(file,n):
 with open(file,'rb') as f:
  for t in ['f4','u1','u2']:
   size=int.from_bytes(f.read(8),'little');yield np.frombuffer(pa.decompress(f.read(size),decompressed_size=np.dtype(t).itemsize*n,codec='zstd'),dtype=t)
def make(p,f,k,sigma,M,idx):
 a=get(p,f);gg=np.load(root/p/f'geom{f}.npz');h,w=map(int,gg['shape3']);n=h*w
 inside=np.unpackbits(gg['grid3'],count=n).astype(bool)
 x,y=grid(p,a,3);b=y*w+x;b[a.e==2]=-1;del x,y
 e=np.ascontiguousarray(a.e);ix=np.flatnonzero(e>0)
 if k==-1:
  mode='main' if p.startswith('H') or sigma==2.5 else 'legacy'
  s,fl,ct=unpacked(root/p/f'map_{f}_3_{sigma:g}_-1_{mode}.zst',n)
 else:
  lut=np.zeros(len(genes(p)),'u2');lut[idx]=np.arange(1,len(idx)+1);G=len(idx)+1
  g=lut[a.g];keep=(g>0)&(e!=2);avail=np.bincount(g[keep],minlength=G)[1:]>0
  mat=M.copy();mat[~avail]=0;norm=np.linalg.norm(mat,axis=0);mat=mat[:,norm>0]/norm[norm>0];assert mat.shape[1]
  sig=np.zeros((len(idx),((mat.shape[1]+7)//8)*8),'f4');sig[:,:mat.shape[1]]=mat
  R=round(2*sigma/3);kernel=np.zeros((2*R+1,)*2);kernel[R,R]=1;kernel=ndi.gaussian_filter(kernel,sigma/3,radius=R).astype('f4')
  s=np.full(n,np.nan,'f4');fl=np.full(n,5,'u1');ct=np.zeros(n,'u2');total=np.empty(n,'i4')
  fn(len(a),ptr(b),ptr(g),ptr(e),ptr(e),-1,G,w,h,R,ptr(kernel),sig.shape[1],ptr(sig),5,ptr(s),ptr(fl),ptr(ct),ptr(total),ptr(None))
  assert np.array_equal(np.bincount(b[keep],minlength=n),total) and ct.sum()==np.sum(keep&(e==0))
  del total,g,keep
 ok=fl==0;cal=ok&(ct>0)
 gids=a.g[ix];fold_id=np.r_[folds(p),np.full(len(genes(p))-ng[p],K)]
 take=(gids==0) if k==-1 else (fold_id[gids]==k)
 ctr=gids>=ng[p];t=ix[take|ctr];rr=b[t];v=s[rr].copy();j=fl[rr].copy();j[rr<0]=6;v[j>0]=np.nan
 return np.repeat(s[cal],ct[cal].astype('i4')),s[ok&inside],(f,a.row[t],a.g[t],v,j),int(ok.sum()),n
def generate(p,sigma):
 dest=P('intermediate')/p;dest.mkdir(exist_ok=True)
 kfold=folds(p)
 for k in [-1]+list(range(K)):
  outpath=dest/f'scores_{sigma:g}_{k}.npz'
  if outpath.exists():continue
  if k>=0:
   path=out/(tag(p,k)+'.npz')
   if not path.is_file():raise RuntimeError(path)
   model=np.load(path);M=model['sig'];idx=model['index'];assert np.array_equal(idx,np.flatnonzero(kfold!=k))
  else:M=idx=None
  allr=[];audit=[]
  for u in groups(p):
   tx=[];gr=[];chunks=[];nvalid=0;n=0
   for f in fieldlist(p):
    if group(p,f)!=u:continue
    a,b,c,d,z=make(p,f,k,sigma,M,idx);tx.append(a);gr.append(b);chunks.append(c);nvalid+=d;n+=z
   cals=[np.concatenate(tx),np.concatenate(gr)];T=[np.quantile(q,.1,method='linear') for q in cals]
   for t,cal,weight in zip(T,cals,['tx','grid']):
    audit.append(dict(pkg=p,unit=u,sigma=sigma,fold=k,weight=weight,T=t,valid=nvalid,ngrid=n,n_in=len(cal),pass_rate=(cal.astype('f8')>t).mean()))
   for f,r,g,s,j in chunks:
    codes=np.column_stack([np.where(j>0,3,np.where(s.astype('f8')>t,1,2)) for t in T]).astype('u1')
    allr.append((np.full(len(g),f,'i2'),r,g,s,j,codes))
   del cals,tx,gr
  pd.DataFrame(audit).to_csv(dest/f'threshold_{sigma:g}_{k}.csv',index=False)
  save(outpath,**{n:np.concatenate(x) for n,x in zip(['fov','row','g','S','flag','state'],zip(*allr))})
  log(p,sigma,k,'scores',len(allr))
if __name__=='__main__':
 todo=pkgs.copy()
 sigma=float(sys.argv[1])
 for p in pkgs:generate_dir=P('intermediate')/p;generate_dir.mkdir(exist_ok=True)
 while todo:
  for p in todo.copy():
   if (out/(tag(p,K-1)+'.npz')).exists():
    generate(p,sigma);todo.remove(p)
  if todo:time.sleep(2)
