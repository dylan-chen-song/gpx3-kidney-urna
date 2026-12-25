from pathlib import Path as P
import os,sys,time,gzip,hashlib,csv,shutil,json,io
import numpy as np,pandas as pd,scipy.sparse as sp,yaml
cfg=yaml.safe_load(P('config.yaml').read_text())
raw=P(os.getenv('RAW','../raw'));root=P(os.getenv('BASE','../GPX3_R345_TroutPy_v2'))/'intermediate';PX=cfg['cosmx_um_per_px']
def ref(n):return pd.read_csv('inputs/ref/'+n+'.csv',dtype={'unit':str,'slide':str},keep_default_na=False)
files=ref('files');units=ref('unit_counts').set_index('unit');probes=ref('negative_probes');qc=ref('QC');gs=ref('gene_slides')
pkgs=list(files.pkg.unique());pkgunit={r.pkg:r.filename.split('_')[1] if r.pkg.startswith('H') else r.name for r in files.itertuples()}
ng={p:int(units.loc[u,'detected']) for p,u in pkgunit.items()}
assert all(ng[p]==cfg['panels'][p[0]] for p in pkgs)
primary=cfg['primary'];legacy_cfg=cfg['legacy'];sens=cfg['sensitivity']
# The input ledger and QC gates are specific to this pre-registered target.
if cfg['target']!='GPX3':raise ValueError('New target requires an independently frozen input ledger and QC gates')
def fieldlist(p):return [0] if p[0]=='H' else sorted(qc[qc.pkg==p].fov.tolist())
def group(p,f):return qc.loc[(qc.pkg==p)&(qc.fov==f),'sample'].iat[0] if p[0]=='C' else pkgunit[p]
def groups(p):return list(dict.fromkeys(group(p,f) for f in fieldlist(p)))
def src(p,key):return raw/next(n for n in files[files.pkg==p].filename if key in n)
def digest(f):
 with open(f,'rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
def save(f,**d):
 t=P(str(f)+'.tmp')
 with t.open('wb') as a:np.savez_compressed(a,**d)
 t.replace(f)
def fold(p,i):
 # SplitMix64 finalizer, high bits identify package. Original 1-based source data row.
 with np.errstate(over='ignore'):
  v=i.astype(np.uint64)+np.uint64(((pkgs.index(p)+1)<<40)+cfg['seed']+0x9e3779b97f4a7c15)
  v=((v^(v>>30))*np.uint64(0xbf58476d1ce4e5b9))
  v=((v^(v>>27))*np.uint64(0x94d049bb133111eb))
  return ((v^(v>>31))%cfg["folds"]).astype('u1')
def genes(p):return (P('inputs/names')/p).read_text().splitlines()[:ng[p]+len(probes[probes.unit==pkgunit[p]])]
dt=np.dtype([('x','f4'),('y','f4'),('row','u4'),('g','u2'),('c','i4'),('e','u1'),('fold','u1')])
def get(p,f):return np.load(root/p/f'{f}.npy',mmap_mode='r').view(np.recarray)
def xy(p,a):return (a.x.astype('f8')*PX,a.y.astype('f8')*PX) if p[0]!='H' else (a.x,a.y)
def grid(p,a,k):
 x,y=xy(p,a);return np.floor(x/k).astype('i4'),np.floor(y/k).astype('i4')
def counts(p,f,a,cc,n):
 ok=(cc>0)&(a.g>0)&(a.g<ng[p])
 X=sp.csr_matrix((np.ones(ok.sum(),'i4'),(cc[ok]-1,a.g[ok]-1)),shape=(n,ng[p]-1))
 sp.save_npz(root/p/f'cell{f}.npz',X,compressed=False)
def log(*a):print(time.strftime('%T'),*a,flush=True)
