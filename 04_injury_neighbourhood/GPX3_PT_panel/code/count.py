"""All-gene 0–50 µm pair counts and leave-one-gene-out 64 µm expectations."""
from pathlib import Path
import os,sys,ctypes as ct
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
D=Path(__file__).resolve().parents[1];I=D/'inputs'
W=Path(os.environ.get('WORK',D.parents[1]/'work'));A=W/'GPX3_allgenes_diffusion';V=W/'GPX3_R345_TroutPy_v2'
lib=ct.CDLL(str(Path(sys.argv[1]).resolve()));fn=lib.weights
ptr=ct.c_void_p;fn.argtypes=[ct.c_long,ptr,ct.c_long,ptr,ptr,ptr];fn.restype=ct.c_int
px=.120280945; t=pd.read_parquet(I/'centers.parquet')
gates=pd.read_csv(I/'gates.csv.gz');qc=pd.read_csv(I/'check_fields.csv').set_index(['pkg','fov'])
def run(p):
 d=A/'intermediate'/p;gate=gates[gates.pkg==p].sort_values('j')
 keep=gate.keep.to_numpy(bool);G=len(gate);assert keep[0] and gate.gene.iloc[0]=='GPX3'
 assert np.array_equal(gate.j,np.arange(G)) and gate.gene.is_unique
 assert np.array_equal(keep,(gate.total>gate.B_total)&gate.fit_status.eq('tested')&(gate.p<.05))
 with np.load(d/'exterior.npz') as ext:
  good=ext['g']<G;r=ext['row'][good];g=ext['g'][good]
 calls=np.load(d/'calls2.npz')['bio'];assert len(calls)==len(r)
 off=0;totals=np.zeros(G,'i8');data=[];checks=[]
 groups=t[t.pkg==p].groupby('fov')
 for f,u in groups:
  sample=u['sample'].iat[0];ref=qc.loc[(p,f)]
  assert u['sample'].nunique()==1 and sample==ref['sample'] and (u.state==0).sum()==ref.PT and (u.state==1).sum()==ref.injured+ref.inflammatory
  dat=np.load(V/'intermediate'/p/f'{f}.npy',mmap_mode='r');dat=dat[dat['g']<G]
  gene=dat['g'].astype('i4');ext=dat['e']>0;end=off+ext.sum()
  assert np.array_equal(r[off:end],dat['row'][ext]) and np.array_equal(g[off:end],gene[ext])
  cl=np.zeros(len(dat),'i1');cl[ext]=calls[off:end];off=end
  other=cl==2;ex=other&keep[gene];gp=gene==0
  assert len(gene)==ref.bio_n and gp.sum()==ref.g_n and ex[gp].sum()==ref.g_pass and ex.sum()==ref.bg_pass+ref.g_pass
  totals+=np.bincount(gene,minlength=G)
  coord=np.column_stack((dat['x'].astype(float),dat['y'].astype(float)))
  scale=(.18 if p=='E4' else .12) if p[0]=='E' else px
  xy=np.ascontiguousarray(coord*scale);cc=np.ascontiguousarray((u[['x','y']].to_numpy()/px)*scale)
  labels=np.ascontiguousarray(u.state.to_numpy('i4'));w=np.zeros((2,len(dat)),dtype='i4')
  assert fn(len(xy),xy.ctypes.data,len(cc),cc.ctypes.data,labels.ctypes.data,w.ctypes.data)==0
  verify=f==min(groups.groups)
  if verify:
   for j in (0,1):
    w2=cKDTree(cc[labels==j]).query_ball_point(xy,50,return_length=True)
    assert np.array_equal(w[j],w2)
  # Local background includes all panel points in a 64 um block, excluding the tested gene.
  bx,by=np.floor(coord.T*px/64).astype('i4')
  key=(by-by.min())*(int(bx.max()-bx.min())+1)+(bx-bx.min())
  B=int(key.max()+1);idx=key*G+gene
  n=np.bincount(idx,minlength=B*G).reshape(B,G)
  x=np.bincount(idx[ex],minlength=B*G).reshape(B,G)
  other_n=n.sum(1,keepdims=True)-n
  other_x=x.sum(1,keepdims=True)-x
  valid=other_n>0
  prob=np.divide(other_x,other_n,out=np.zeros((B,G)),where=valid)
  ok=valid.ravel()[idx]
  assert np.isclose(prob.ravel()[idx[gp]].sum(),ref.expected,atol=1e-7)
  for j,s in enumerate(['low','high']):
   ww=w[j]
   def agg(mask):return np.bincount(gene[mask],weights=ww[mask],minlength=G).astype('i8')
   ng=np.bincount(idx,weights=ww,minlength=B*G).reshape(B,G)
   obs=agg(ex&ok);raw=agg(other&ok);expected=(ng*prob).sum(0)
   v=pd.DataFrame(dict(pkg=p,sample=sample,fov=f,arm=s,centers=int((labels==j).sum()),j=np.arange(G),
          total=ng.sum(0).astype('i8'),matched=(ng*valid).sum(0).astype('i8'),unique_points=np.bincount(gene[ww>0],minlength=G),
          raw_other=raw,observed=obs,extra=agg(ex),expected=expected))
   assert np.array_equal(obs,raw*keep)
   if verify:
    for m in [0,1,G//2,G-1]:
     ii=gene==m
     b0=np.bincount(key[~ii],minlength=B);b1=np.bincount(key[~ii&ex],minlength=B)
     pr=np.divide(b1,b0,where=b0>0,out=np.zeros(B))
     assert np.isclose((pr[key[ii]]*ww[ii]).sum(),expected[m],atol=1e-9)
   data.append(v)
  checks.append([p,f,sample,len(dat),len(cc),w[0].sum(),w[1].sum(),verify])
 assert off==len(calls) and np.array_equal(totals,gate.total.to_numpy())
 print(p,'checked',len(checks),flush=True)
 return pd.concat(data,ignore_index=True),checks
with ThreadPoolExecutor(max_workers=4) as pool:res=list(pool.map(run,sorted(t.pkg.unique())))
z=pd.concat([m[0] for m in res],ignore_index=True)
z.to_parquet(I/'field_counts.parquet',index=False)
pd.DataFrame(sum([m[1] for m in res],[]),columns='pkg fov sample bio_n centers low_pairs high_pairs scipy_verified'.split()).to_csv(I/'field_checks.csv',index=False)
