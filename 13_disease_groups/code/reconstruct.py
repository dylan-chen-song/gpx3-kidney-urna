"""Materialize frozen GPX3 numerator, patient and spatial background counts. No new gene fits."""
from pathlib import Path
import numpy as np,pandas as pd,scipy.sparse as sp,h5py,gzip,os
from scipy.spatial import cKDTree
from hashlib import sha256
P=Path(os.getenv('GPXROOT','data/Project'))
A=Path(os.getenv('ALLGENES','../../work/GPX3_allgenes_diffusion'))
V=Path(os.getenv('R345','../../work/GPX3_R345_TroutPy_v2'))
H=P/'Hamburg/raw'
M=P/'V11_2/GPX3_v11_2/audit/mapping/checkpoints'
I=Path('inputs');R=Path('results')
qc=pd.read_csv(A/'inputs/ref/QC.csv'); e=pd.read_csv(I/'Edinburgh.csv')
e['pkg']=e.Slide_ID.map(dict(Biopsy1='E1',Biopsy2='E2',Biopsy3='E3',Nephrectomy='E4'))
assert not e.duplicated(['pkg','FOV']).any()
a=pd.read_csv(V/'inputs/E.csv')[['pkg','fov','sample']].drop_duplicates()
assert set(zip(a.pkg,a.fov,a['sample']))==set(zip(e.pkg,e.FOV,e.Specimen_ID))
c=pd.read_csv(P/'gpx3_spatial_data/Calgary_GSE325587/GSE325587_processed_metadata.csv.gz',usecols=['slide_ID_numeric','fov','fovAnnotation']).drop_duplicates()
c['pkg']='C'+c.slide_ID_numeric.astype(str)
cc=qc[qc.pkg.str.startswith('C')]
assert set(zip(c.pkg,c.fov,c.fovAnnotation))==set(zip(cc.pkg,cc.fov,cc['sample']))
cc[['pkg','fov','sample']].to_csv(I/'Calgary.csv',index=False)
with h5py.File(H/'GSE294965_processed_data.h5ad') as f:
 obs=f['obs']; xy=f['obsm/spatial'][:]; assert np.array_equal(xy[:,0],obs['x'][:]) and np.array_equal(xy[:,1],obs['y'][:])
 def cat(s):return obs[s+'/categories'].asstr()[:][obs[s+'/codes'][:]]
 ids=obs['Patient_Sample_ID/categories'].asstr()[:]; code=obs['Patient_Sample_ID/codes'][:]; slides=cat('Slide_ID')
 hd=pd.DataFrame(dict(sample=ids[code],diagnosis=cat('Disease'),slide=slides)).drop_duplicates()
 assert len(hd)==hd['sample'].nunique()==63
 hd.to_csv(I/'Hamburg.csv',index=False)
code=np.argsort(np.argsort(ids))[code];ids=np.sort(ids)
disease=hd.set_index('sample').diagnosis.to_dict()
def summarize(z):
 bg=z.bio_n-z.g_n; ok=(bg>0)&(z.g_n>0)
 z['expected']=np.where(ok,z.g_n*z.bg_pass/bg.where(bg>0),0.)
 z['observed']=z.g_pass*ok;z['matched']=z.g_n*ok
 return z
def ham(p,t,g,state,keep):
 slide=str(t.unit.iloc[0]);file=next(H.glob('*_'+slide+'_cells.parquet.gz'));gsm=file.name.split('_')[0]
 st=pd.read_parquet(M/(gsm+'_baseline_sufficient_stats.parquet'))
 with gzip.open(file,'rb') as f: raw=pd.read_parquet(f,columns=['cell_id','x_centroid','y_centroid'])
 co=raw[['x_centroid','y_centroid']].to_numpy(); sel=slides==slide
 dd,idx=cKDTree(xy[sel]).query(co);pa=code[sel][idx]
 arr=np.load(V/'intermediate'/p/'0.npy',mmap_mode='r').view(np.recarray)
 ext=arr[(arr.e>0)&(arr.g<480)]; assert np.array_equal(ext.g,g)
 dis,near=cKDTree(co).query(np.column_stack([ext.x,ext.y])); valid=dis<=25
 b=(np.floor(ext.x/64).astype('int64')<<32)|np.floor(ext.y/64).astype('int64')
 tg=g==0;other=state==2
 f=pd.DataFrame(dict(p=pa[near],b=b,bio_check=np.ones(len(g),'i4'),g_check=tg,g_O=tg&other,g_U=tg&(state==3),g_C=tg&(state==1),g_pass=tg&other&keep[g],bg_pass=(~tg)&other&keep[g]))
 cnt=f.loc[valid].groupby(['p','b'],as_index=False).sum()
 z=st.merge(cnt,on=['p','b'],how='outer',validate='1:1').fillna(0)
 assert np.array_equal(z.g_check,z.g_o) and np.array_equal(z.bio_check,z.bio_o),(p,abs(z.g_check-z.g_o).sum(),abs(z.bio_check-z.bio_o).sum())
 z['sample']=ids[z.p.astype(int)];z['diagnosis']=z['sample'].map(disease)
 assert z.diagnosis.notna().all()
 z['bx']=z.b.to_numpy()>>32;z['by']=z.b.to_numpy()%(2**32);z['fov']=0
 z['pkg']=p
 print(p,'mapping verified:',z['sample'].nunique(),z.g_o.sum(),tg.sum(),flush=True)
 return summarize(z)
results=[];checks=[];allg=[];fl=[]
m=pd.read_parquet(A/'results/by_unit_legacy.parquet').query("level=='package'")
for p,u in m.groupby('pkg'):
 u=u.sort_values('j');G=len(u);assert np.array_equal(u.j,np.arange(G)) and u.gene.iloc[0]=='GPX3'
 keep=((u.total>u.B_total)&(u.p<.05)&(u.fit_status=='tested')).to_numpy();assert keep[0]
 allg.append(u[['pkg','unit','j','gene','total','B_total','p','fit_status']].assign(keep=keep))
 d=A/'intermediate'/p; t=pd.read_parquet(d/'blocks.parquet'); n=sp.load_npz(d/'n.npz')[:,:G]
 with np.load(d/'exterior.npz') as a:
  gene=a['g'];sel=gene<G;g=gene[sel];b=a['block'][sel]
 state=np.load(d/'calls2.npz')['bio'];assert len(g)==len(state)
 def count(mask):return np.bincount(b[mask],minlength=len(t))
 z=t.copy();z['g_n']=n[:,0].toarray().ravel();z['bio_n']=np.asarray(n.sum(axis=1)).ravel()
 z['g_o']=count(g==0);z['g_O']=count((g==0)&(state==2));z['g_C']=count((g==0)&(state==1));z['g_U']=count((g==0)&(state==3))
 z['g_pass']=z.g_O;z['bg_pass']=count((g!=0)&(state==2)&keep[g])
 z=summarize(z); ref=u.iloc[0]; pp=100*(z.observed.sum()-z.expected.sum())/z.g_n.sum()
 assert np.allclose([z.g_n.sum(),z.bio_n.sum(),z.g_O.sum(),z.g_o.sum(),z.matched.sum(),pp],[ref.total,u.total.sum(),ref.O,ref.outside,ref.D,ref.legacy_layer_pp*ref.D/ref.total],rtol=1e-10)
 checks.append(dict(pkg=p,slide=ref.unit,g_n=ref.total,bio_n=u.total.sum(),g_O=ref.O,g_o=ref.outside,excess_pp=pp,ref_pp=ref.legacy_layer_pp*ref.D/ref.total,kept_genes=keep.sum()))
 z['pkg']=p;z['slide']=ref.unit
 if p[0]=='H' and p!='H9':
  z=ham(p,t,g,state,keep)
 elif p=='H9':z['sample']='unlinked_H9'
 elif p[0]=='C':z['sample']=z.unit
 elif p[0]=='E':z['sample']=z.fov.map(e[e.pkg==p].set_index('FOV').Specimen_ID)
 else:z['sample']='W'+z.fov.astype(str)
 assert z['sample'].notna().all()
 z['study']=ref.study;z['slide']=ref.unit
 cols='study pkg slide sample fov bx by g_n bio_n g_o g_C g_U g_O g_pass bg_pass matched observed expected'.split()
 results.append(z[cols]);print(p,'pp',round(pp,5),flush=True)
pd.concat(results).to_parquet(I/'blocks.parquet',index=False);pd.concat(allg).to_csv(I/'gates.csv.gz',index=False)
pd.DataFrame(checks).to_csv(R/'checks.csv',index=False)
