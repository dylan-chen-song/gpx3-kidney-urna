from base import *
import ctypes,random,gc
out=P('intermediate/references');out.mkdir(exist_ok=True)
def partition(p):
 if p[0]=='H':
  # Preassigned independent run folds, alternating run order in unit_counts
  runs=list(dict.fromkeys(units.loc[pkgunit[x],'run'] for x in pkgs[9:]))
  return 'H'+str(runs.index(units.loc[pkgunit[p],'run'])%2)+'test'
 return p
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
