"""Recheck the seven hits with an independent spatial search and frozen sparse matrices."""
import os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import load_npz
D=Path(__file__).resolve().parents[1];I=D/'inputs';R=D/'results'
W=Path(os.environ.get('WORK',D.parents[1]/'work'));A=W/'GPX3_allgenes_diffusion';V=W/'GPX3_R345_TroutPy_v2'
hits=pd.read_csv(R/'all30.csv').gene.tolist();ctr=pd.read_parquet(I/'centers.parquet')
gates=pd.read_csv(I/'gates.csv.gz')
def one(p):
 d=A/'intermediate'/p;gt=gates[gates.pkg==p].sort_values('j')
 G=len(gt);ii=gt.set_index('gene').loc[hits].j.to_numpy();keep=gt.keep.to_numpy();assert keep[ii].all()
 t=pd.read_parquet(d/'blocks.parquet')
 N=load_npz(d/'n.npz')[:,:G].tocsr()
 n=np.asarray(N.sum(axis=1)).ravel()
 assert np.array_equal(np.asarray(N.sum(axis=0)).ravel(),gt.total)
 with np.load(d/'exterior.npz') as z:
  sel=z['g']<G;eg=z['g'][sel];eb=z['block'][sel];er=z['row'][sel]
 O=np.load(d/'calls2.npz')['bio']==2
 good=O & keep[eg];bgn=np.bincount(eb[good],minlength=len(n))
 pair_rows=er[good & np.isin(eg,ii)]
 nt=N[:,ii].toarray()
 xt=np.stack([np.bincount(eb[O & (eg==j)],minlength=len(n)) for j in ii],axis=1)
 den=n[:,None]-nt;prob=np.divide(bgn[:,None]-xt,den,where=den>0,out=np.zeros(den.shape))
 assert (prob>=0).all()
 scale=(.18 if p=='E4' else .12) if p[0]=='E' else .120280945
 out=[]
 for f,u in ctr[ctr.pkg==p].groupby('fov'):
  a=np.load(V/'intermediate'/p/f'{f}.npy',mmap_mode='r');a=a[np.isin(a['g'],ii)]
  xy=np.column_stack((a['x'],a['y'])).astype(float)
  key=np.floor(xy*.120280945/64).astype(int)
  bt=t[t.fov==f];bi=bt.set_index(['bx','by']).index.get_indexer(pd.MultiIndex.from_arrays(key.T))
  assert (bi>=0).all(); block=bt.index.to_numpy()[bi]
  obs=np.isin(a['row'],pair_rows,kind='sort')
  for i,gene in enumerate(hits):
   take=a['g']==ii[i];b=block[take]; points=cKDTree(xy[take]*scale)
   valid=den[b,i]>0
   for status in [0,1]:
    centers=u.loc[u.state==status,['x','y']].to_numpy()/.120280945*scale
    if not len(centers) or not len(b):continue
    # Sum per-center counts directly, using the tree of molecules (reverse query).
    dist=cKDTree(centers).sparse_distance_matrix(points,50,output_type='ndarray')
    j=dist['j']
    out.append([p,u['sample'].iat[0],gene,status,len(j),np.count_nonzero((obs[take]&valid)[j]),prob[b[j],i].sum()])
 print(p,'ok',flush=True)
 return out
with ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(one,sorted(ctr.pkg.unique())))
y=pd.DataFrame(sum(results,[]),columns='pkg sample gene status n obs expected'.split()).groupby(['pkg','sample','gene','status']).sum()
y['excess']=100*(y.obs-y.expected)/y.n
v=y.xs(1,level='status').excess-y.xs(0,level='status').excess
c=pd.read_csv(R/'all30_patient_pairs.csv').set_index(['pkg','sample','gene'])[['delta_pp']].join(v.rename('independent_pp'))
c['abs_diff']=(c.delta_pp-c.independent_pp).abs()
assert len(c)==30*len(hits) and c.abs_diff.max()<1e-8 and c.independent_pp.lt(0).all()
c.to_csv(R/'independent_check.csv');print(len(c),c.abs_diff.max())
