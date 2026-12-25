"""Build annotations matched to frozen registered coordinates. No GPX3 selection."""
from pathlib import Path
import os,numpy as np,pandas as pd,h5py
D=Path(__file__).resolve().parents[1];I=D/'inputs'
W=Path(os.environ.get('WORK',D.parents[1]/'work'));A=W/'GPX3_allgenes_diffusion'
P=Path(os.environ.get('PROJECT','data/Project'))
with h5py.File(P/'gpx3_spatial_data/Calgary_GSE325587/GSE325587_ALL_SLIDES_processed_object.h5ad') as h:
 o=h['obs'];bar=pd.Series(o['Barcodes'].asstr()[:]).str.split('_',expand=True)
 v=o['Resident_cell_annotation'];code=v['codes'][:];labels=np.where(code>=0,v['categories'].asstr()[:][code],'NA')
 c=pd.DataFrame(dict(pkg='C'+bar[0].str[5],fov=bar[1].astype(int),id=bar[2].astype(int),label=labels))
 c=c.merge(pd.read_csv(I/'Calgary_FOV_labels.csv')[['pkg','fov','sample']],on=['pkg','fov'],how='left',validate='m:1')
 c['state']=c.label.map({'Proximal tubule HAVCR1-':0,'Injured Proximal Tubule HAVCR1+':1})
e=pd.read_csv(P/'hivis_work/E.csv').rename(columns={'sub':'label'})
e['state']=e.label.map({'PT':0,'PT Injured':1,'PT Inflammatory':1})
t=pd.concat([c,e],ignore_index=True)
out=[]
for (p,f),u in t.groupby(['pkg','fov']):
 assert u['sample'].nunique()==1
 with np.load(A/'intermediate'/p/f'dist{f}.npz') as a:cen=a['centers'][u.id.to_numpy(int)-1]
 assert np.isfinite(cen).all()
 v=u[['pkg','fov','id','sample','label','state']].copy()
 v[['x','y']]=cen;out.append(v.dropna(subset=['state']))
z=pd.concat(out,ignore_index=True);z.state=z.state.astype(int)
z.to_parquet(I/'centers.parquet',index=False)
print(len(z),z.groupby('state').size().to_dict())
