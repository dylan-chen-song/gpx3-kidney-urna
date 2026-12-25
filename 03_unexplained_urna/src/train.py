from ori import partition,cluster,out
from base import *
cfg2=json.loads(P('plan.json').read_text());K=cfg2['folds']
def folds(p):
 ns=genes(p)[:ng[p]];idx=sorted(range(len(ns)),key=lambda i:hashlib.sha256(f"{os.getenv('ASSIGN_SEED','12')}|{ns[i]}".encode()).digest())
 y=np.empty(len(ns),'i2');y[idx]=np.arange(len(ns))%K;return y
def tag(p,k):return f'{partition(p)}_{k}'
def cells(p,f):
 A=sp.load_npz(root/p/f'cell{f}.npz');a=get(p,f)
 ii=np.flatnonzero((a.c>0)&(a.g==0));v=np.bincount(a.c[ii],minlength=A.shape[0]+1)[1:]
 assert len(v)==A.shape[0]
 return sp.hstack([sp.csr_matrix(v.astype('i4')[:,None]),A],format='csr')
def prepare(p):
 path=out/(p+'_sample.npz')
 if path.exists():return
 X=[];I=[];T=[]
 rng=np.random.default_rng(12+pkgs.index(p));cap=cfg2['leiden_cap']
 for f in fieldlist(p):
  m=cells(p,f);ii=np.flatnonzero((m.sum(axis=1).A1>=30)&(np.diff(m.indptr)>=10))
  val=rng.random(len(ii));ix=np.argsort(val)[:cap];idx=ii[ix]
  X.append(m[idx]);I.append((pkgs.index(p)+1)*10**12+int(f)*10**7+idx+1);T.append(val[ix])
 t=np.concatenate(T);q=np.argsort(t)[:cap];A=sp.vstack(X,format='csr')[q];A.sort_indices()
 save(path,ids=np.concatenate(I)[q],priority=t[q],data=A.data,indices=A.indices,indptr=A.indptr,shape=A.shape)
 log(p,'prepared',len(t),len(q))
def fit(p):
 train=[x for x in pkgs if x[0]==p[0] and (partition(x)!=partition(p) or p=='W1')]
 A=[];ids=[];v=[]
 for x in train:
  assert genes(x)[:ng[x]]==genes(p)[:ng[p]]
  q=np.load(out/(x+'_sample.npz'));A.append(sp.csr_matrix((q['data'],q['indices'],q['indptr']),shape=q['shape']));ids.append(q['ids']);v.append(q['priority'])
 a=sp.vstack(A,format='csr');ids=np.concatenate(ids);order=np.argsort(np.concatenate(v));a=a[order];ids=ids[order];del A
 kfold=folds(p)
 for k in range(K):
  key=tag(p,k);path=out/(key+'.npz')
  if path.exists():continue
  index=np.flatnonzero(kfold!=k)
  z=a[:,index];size=z.sum(axis=1).A1;sel=np.flatnonzero((size>=30)&(np.diff(z.indptr)>=10))[:cfg2['leiden_cap']]
  si=sel[np.argsort(ids[sel])];size=size[si];med=np.median(size);m=z[si].astype('f4');del z
  m.data=np.log1p(m.data*np.repeat(np.float32(med)/size.astype('f4'),np.diff(m.indptr)))
  labels=cluster(m,key)
  n=np.bincount(labels);mean=sp.csr_matrix((1./n[labels],(labels,np.arange(len(labels)))),shape=(len(n),len(labels)))
  sig=(mean@m).toarray().T
  save(path,training=train,index=index,med=med,ids=ids[si],cluster=labels,n=n,sig=sig)
  log(key,'ready',len(si),len(n),med)
if __name__=='__main__':
 if sys.argv[1]=='prepare':
  from concurrent.futures import ProcessPoolExecutor
  pd.DataFrame([dict(pkg=p,gene_id=i,gene=g,fold=int(v)) for p in pkgs for i,(g,v) in enumerate(zip(genes(p),folds(p)))]).to_csv('qc/gene_folds.csv',index=False)
  with ProcessPoolExecutor(3) as pool:list(pool.map(prepare,pkgs))
 else:
  for p in sys.argv[1:]:fit(p)
