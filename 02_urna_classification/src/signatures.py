from base import *
import ctypes,random,gc
out=root/'references';out.mkdir(exist_ok=True)
def partition(p):
 if p[0]=='H':
  # Preassigned independent run folds, alternating run order in unit_counts
  runs=list(dict.fromkeys(units.loc[pkgunit[x],'run'] for x in pkgs[9:]))
  return 'H'+str(runs.index(units.loc[pkgunit[p],'run'])%2)+'test'
 return p
def load(p,annot,omit=-1):
 d=root/p;S=[];keys=[];labels=[]
 if annot:m=pd.read_parquet(d/'labels.parquet')
 for f in fieldlist(p):
  A=sp.load_npz(d/f'cell{f}.npz')
  if omit>=0:
   assert p=='W1'
   a=get(p,f);k=(a.c>0)&(a.g>0)&(a.g<ng[p])&(a.fold==omit)
   A=A-sp.csr_matrix((np.ones(k.sum(),'i4'),(a.c[k]-1,a.g[k]-1)),shape=A.shape);A.eliminate_zeros();assert A.data.min()>0
  if annot:
   mm=m[m.fov==f].dropna(subset=['sub']);ix=mm.id.to_numpy()-1;assert ix.min()>=0
   labels.extend(mm['sub'].tolist())
  else:ix=np.flatnonzero(np.diff(A.indptr))
  S.append(A[ix]);keys.append(((pkgs.index(p)+1)*10**12+int(f)*10**7+ix+1).astype('i8'))
 return sp.vstack(S,format='csr'),np.concatenate(keys),labels
def cluster(A,tag):
 import igraph as ig
 params=cfg['leiden'];seed=params['seed'];n=len(A.indptr)-1;dim=min(params['PCs'],n-1,A.shape[1]-1);k=min(params['neighbors'],n-1)
 mu=np.asarray(A.sum(axis=0,dtype='f8')).ravel()/n
 cov=(A.T@A).toarray().astype('f8')/n-np.outer(mu,mu)
 vals,vec=np.linalg.eigh(cov);basis=vec[:,::-1][:,:dim];Y=np.ascontiguousarray(A@basis.astype('f4')-(mu@basis).astype('f4'),dtype='f4')
 ii=np.empty((n,k),'i4');ds=np.empty((n,k),'f4');fn=ctypes.CDLL('./knn.so').knn;fn.restype=None
 ptr=lambda x:ctypes.c_void_p(x.ctypes.data)
 log(tag,'PCA',Y.shape)
 fn(ptr(Y),n,dim,k,ptr(ii),ptr(ds),seed,6)
 log(tag,'neighbors')
 np.savez(out/(tag+'_pca_knn.npz'),mu=mu,basis=basis,eigen=vals,idx=ii,dist=ds)
 # Locally scaled Gaussian kNN weights, symmetric union
 wt=np.exp(-np.square(ds/np.maximum(ds[:,-1:],1e-8)))
 W=sp.csr_matrix((wt.ravel(),ii.ravel(),np.arange(n+1,dtype='i4')*k),shape=(n,n));W.sort_indices()
 U=sp.triu(W.maximum(W.T),k=1,format='coo');del W,wt,ds,ii,Y
 edges=np.column_stack([U.row,U.col]).astype('i8')
 G=ig.Graph(n=n,edges=edges,directed=False);del edges
 ig.set_random_number_generator(random.Random(seed))
 cl=G.community_leiden(objective_function='modularity',weights=U.data,resolution=cfg['leiden']['resolution'],n_iterations=2)
 return np.array(cl.membership,dtype='i4')
def fit(p,legacy=False,omit=-1):
 tag=partition(p)+('_leiden' if legacy and p[0]!='H' else '_main')+('' if omit<0 else f'_fold{omit}')
 dest=out/(tag+'.npz')
 if dest.exists():return
 ann=p[0]!='H' and not legacy
 train=([x for x in pkgs if x[0]==p[0] and partition(x)!=partition(p)] if p!='W1' else [p])
 assert all(genes(x)[:ng[x]]==genes(p)[:ng[p]] for x in train)
 log(tag,train)
 mat=[load(x,ann,omit) for x in train];A=sp.vstack([x[0] for x in mat],format='csr')
 ids=np.concatenate([x[1] for x in mat]);L=sum([x[2] for x in mat],[]);del mat
 sizes=np.asarray(A.sum(axis=1)).ravel();keep=(sizes>0) if ann else ((sizes>=cfg['leiden']['min_counts'])&(np.diff(A.indptr)>=cfg['leiden']['min_genes']))
 n0=len(sizes);ids=ids[keep];sizes=sizes[keep];med=np.median(sizes)
 A=A[keep].astype('f4');A.data=np.log1p(A.data*np.repeat(np.float32(med)/sizes.astype('f4'),np.diff(A.indptr)))
 log(tag,'normalized',A.shape,med)
 if ann:types,cl=np.unique(np.array(L,dtype=str)[keep],return_inverse=True)
 else:
  cl=cluster(A,tag);types=np.array(['L'+str(i) for i in range(cl.max()+1)])
 n=np.bincount(cl);M=sp.csr_matrix((1./n[cl],(cl,np.arange(len(cl)))),shape=(len(n),len(cl)))
 sig=(M@A).toarray().T
 assert len(types)==len(n) and np.all(n>0)
 genes_ref=genes(p)[1:ng[p]];assert cfg['target'] not in genes_ref
 save(dest,sig=sig,genes=np.array(genes_ref),types=types,n=n,med=med,train=np.array(train),ids=ids,cluster=cl,n_start=n0)
 pd.DataFrame(dict(reference=tag,training=' '.join(train),labels=types,n=n,n_start=n0,n_used=len(ids),genes=len(genes_ref),median=med,matrix_sha256=hashlib.sha256(sig.tobytes()).hexdigest(),training_sha256=hashlib.sha256(ids.tobytes()).hexdigest())).to_csv('qc/ref_'+tag+'.csv',index=False)
 log(tag,'saved',len(types),n.sum())
if __name__=='__main__':
 for p in sys.argv[1:]:
  if p=='folds':
   for k in range(10):fit('W1',omit=k)
  else:fit(p.split(':')[0],':' in p)
  gc.collect()
