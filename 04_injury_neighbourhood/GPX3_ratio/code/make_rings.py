"""Regenerate point-pair sufficient statistics from frozen files. Compile rings.cpp first."""
import os,ctypes as ct,sys,h5py,numpy as np,pandas as pd
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
D=Path(__file__).resolve().parents[1];I=D/'inputs'
W=Path(os.environ.get('WORK',D.parents[1]/'work'));A=W/'GPX3_allgenes_diffusion';V=W/'GPX3_R345_TroutPy_v2'
P=Path(os.environ.get('PROJECT','data/Project'))
px=.120280945
gates=pd.read_csv(I/'gates.csv.gz');b=pd.read_parquet(I/'blocks.parquet')
lib=ct.CDLL(str(Path(sys.argv[1]).resolve()));fn=lib.count;fn.restype=None
ptr=ct.c_void_p;fn.argtypes=[ct.c_long,ptr,ptr,ptr,ct.c_long,ptr,ptr,ptr]
with h5py.File(P/'gpx3_spatial_data/Calgary_GSE325587/GSE325587_ALL_SLIDES_processed_object.h5ad') as h:
 o=h['obs'];bar=pd.Series(o['Barcodes'].asstr()[:]).str.split('_',expand=True)
 v=o['Resident_cell_annotation'];code=v['codes'][:];labels=np.where(code>=0,v['categories'].asstr()[:][code],'NA')
 c=pd.DataFrame(dict(pkg='C'+bar[0].str[5],fov=bar[1].astype(int),id=bar[2].astype(int),label=labels))
 c=c.merge(pd.read_csv(I/'Calgary_FOV_labels.csv')[['pkg','fov','sample']],on=['pkg','fov'],how='left',validate='m:1')
 c['state']=c.label.map({'Proximal tubule HAVCR1-':0,'Injured Proximal Tubule HAVCR1+':1}).fillna(-1).astype(int)
c['random']=False;c.loc[np.random.default_rng(1).choice(len(c),10000,replace=False),'random']=True
e=pd.read_csv(P/'hivis_work/E.csv').rename(columns={'sub':'label'})
e['state']=e.label.map({'PT':0,'PT Injured':1,'PT Inflammatory':2}).fillna(-1).astype(int)
rand=pd.read_csv(I/'edin_random10k.csv')
e=e.merge(rand.assign(random=True),on=['pkg','fov','id'],how='left',validate='1:1');e['random']=e.random.eq(True)
assert c.random.sum()==e.random.sum()==10000
t=pd.concat([c,e],ignore_index=True);assert t['sample'].notna().all()
names=['PT','Injured','Inflammatory','Random'];rows=[];checks=[];spot=[]
def run(p):
 d=A/'intermediate'/p;gate=gates[gates.pkg==p].sort_values('j');keep=gate.keep.to_numpy(bool);assert keep[0] and gate.gene.iloc[0]=='GPX3'
 with np.load(d/'exterior.npz') as ext:
  good=ext['g']<len(keep);r=ext['row'][good];g=ext['g'][good]
 calls=np.load(d/'calls2.npz')['bio'];assert len(calls)==len(r)
 off=0
 for f,u in t[t.pkg==p].groupby('fov'):
  assert u['sample'].nunique()==1
  sample=u['sample'].iat[0]; dat=np.load(V/'intermediate'/p/f'{f}.npy',mmap_mode='r'); dat=dat[dat['g']<len(keep)]
  x=dat['x'].astype(float);y=dat['y'].astype(float);coord=np.column_stack((x,y));gene=dat['g'];ext=dat['e']>0
  end=off+ext.sum()
  assert np.array_equal(r[off:end],dat['row'][ext]) and np.array_equal(g[off:end],gene[ext])
  cl=np.zeros(len(dat),'i1');cl[ext]=calls[off:end];off=end
  gp=gene==0;ex=(cl==2)&keep[gene]
  kinds=np.select([~gp&ex,~gp,~ext,cl==2,cl==1,cl==3],[1,0,2,3,4,5],default=-1).astype('i4');assert kinds.min()>=0
  bb=b[(b.pkg==p)&(b.fov==f)].set_index(['bx','by'])
  assert set(bb['sample'])=={sample}
  bg=bb.bio_n-bb.g_n;score=(bb.bg_pass/bg.where(bg>0)).fillna(-1)
  key=np.floor(coord[gp]*px/64).astype(int)
  expected=np.zeros(len(dat));expected[gp]=score.loc[pd.MultiIndex.from_arrays(key.T)].to_numpy()
  got=[len(dat),gp.sum(),(kinds==3).sum(),(kinds==1).sum(),(kinds==4).sum(),(kinds==5).sum(),expected[expected>0].sum()]
  ref=bb[['bio_n','g_n','g_pass','bg_pass','g_C','g_U','expected']].sum().to_numpy()
  assert np.allclose(got,ref,rtol=1e-10),(p,f,got,ref)
  with np.load(d/f'dist{f}.npz') as a:cen=a['centers'][u.id.to_numpy(int)-1]
  assert np.isfinite(cen).all()
  sel=u.state.to_numpy()>=0;rr=u.random.to_numpy(bool)
  centers=np.vstack([cen[sel],cen[rr]])/px
  codes=np.r_[u.state.to_numpy()[sel],np.full(rr.sum(),3)].astype('i4')
  checks.append([p,sample,f,len(cen),*np.bincount(codes,minlength=4),*got])
  native=(.18 if p=='E4' else .12) if p[0]=='E' else px
  for scale in dict.fromkeys([native,px]):
   xy=np.ascontiguousarray(coord*scale);cc=np.ascontiguousarray(centers*scale)
   out=np.zeros((4,50,8),dtype=float)
   fn(len(xy),xy.ctypes.data,kinds.ctypes.data,expected.ctypes.data,len(cc),cc.ctypes.data,codes.ctypes.data,out.ctypes.data)
   assert out.min()>=0
   if f==t.loc[t.pkg==p,'fov'].min():
    from scipy.spatial import cKDTree
    tr=cKDTree(xy)
    for j in np.unique(codes):
     pts=cc[codes==j]; ids=tr.query_ball_point(pts,50)
     ii=np.concatenate(ids).astype(int);zz=np.repeat(pts,[len(v) for v in ids],axis=0)
     bins=np.maximum(0,np.ceil(np.sqrt(((xy[ii]-zz)**2).sum(1))).astype(int)-1)
     hist=np.bincount(bins*6+kinds[ii],minlength=300).reshape(50,6)
     assert np.array_equal(hist,out[j,:,:6]),(p,f,j,np.abs(hist-out[j,:,:6]).sum())
     spot.append([p,f,scale,names[j],len(ii),True])
   for j in np.unique(codes):
    rows.extend([p,sample,f,scale,names[j],int((codes==j).sum()),i+1,*v] for i,v in enumerate(out[j]))
 assert off==len(calls)
 print('Verified',p,flush=True)
with ThreadPoolExecutor(max_workers=4) as pool:list(pool.map(run,['E1','E2','E3','E4','C1','C2','C3','C4']))
pd.DataFrame(rows,columns='pkg sample fov scale state centers um bg_other bg_pass inside extra celllike unscored expected unmatched_extra'.split()).sort_values(['pkg','sample','fov','scale','state','um']).to_parquet(I/'rings.parquet',index=False)
pd.DataFrame(checks,columns='pkg sample fov mapped PT injured inflammatory random bio_n g_n g_pass bg_pass g_C g_U expected'.split()).sort_values(['pkg','fov']).to_csv(I/'check_fields.csv',index=False)
pd.DataFrame(spot,columns='pkg fov scale state n_pairs verified'.split()).sort_values(['pkg','fov','scale','state']).to_csv(I/'crosscheck.csv',index=False)
