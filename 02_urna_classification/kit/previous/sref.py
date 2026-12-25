from prepare import *
import scipy.sparse as ss
v=pd.read_csv('vpt.csv.gz');ct=np.unique(v.cell_types_full);allcounts=[];cls=[];slides=[]
for s in [1,2,3,4]:
 pkg=f'C{s}';p=Path('work')/pkg;z=np.load(p/'info.npz');g=z['genes'];j=int(z['J'])
 if allcounts:assert np.array_equal(gg,g)
 gg=g
 for f,q in v[v.pkg==pkg].groupby('fov'):
  a=np.fromfile(p/f'{f}.bin',dtype=dtype).view(np.recarray)
  t=pd.Index(q.id).get_indexer(a.id)
  b=np.bincount((t+1)*len(g)+a.g,minlength=(len(q)+1)*len(g)).reshape(-1,len(g))[1:]
  cls.extend(pd.Index(ct).get_indexer(q.cell_types_full));slides.extend([s]*len(q));allcounts.append(ss.csr_matrix(b.astype('i4')))
 print(s,flush=True)
X=ss.vstack(allcounts);del allcounts
for excl in [True,False]:
 m=X.copy()
 if excl:m.data[m.indices==j]=0;m.eliminate_zeros()
 size=np.asarray(m.sum(1)).ravel()
 for s in [1,2,3,4]:
  keep=(np.array(slides)!=s)&(size>0);target=np.median(size[keep]);train=m[keep].astype('f4');train.data=np.log1p(train.data*np.repeat(target/size[keep],np.diff(train.indptr)))
  cn=np.array(cls)[keep];n=np.bincount(cn,minlength=len(ct));w=ss.csr_matrix((1/n[cn],(cn,np.arange(len(cn)))),shape=(len(ct),len(cn)))
  sig=(w@train).toarray().T
  np.savez(f'sig/{s}_{int(excl)}.npz',genes=g,ct=ct.astype(str),n=n,target=target,sig=sig)
  print(s,excl,target,(n>0).sum(),flush=True)
