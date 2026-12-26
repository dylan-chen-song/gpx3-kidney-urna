from pathlib import Path
import os, numpy as np,pandas as pd,h5py,gzip,re
I=Path('inputs');P=Path(os.getenv('GPXROOT','data/Project'))
V=Path(os.getenv('R345','../../work/GPX3_R345_TroutPy_v2'))
with h5py.File(P/'gpx3_spatial_data/Calgary_GSE325587/GSE325587_ALL_SLIDES_processed_object.h5ad') as f:
 o=f['obs']
 def val(k):
  a=o[k];return pd.Categorical.from_codes(a['codes'][:],a['categories'].asstr()[:])
 d=pd.DataFrame({a:val('NANOSTRING_'+a) for a in ('Run_name','slide_ID_numeric','fov','fovAnnotation')})
 d['diagnosis']=val('Treatment_expanded');d=d[d.Run_name=='Run5830'].copy()
 d['pkg']='C'+d.slide_ID_numeric.astype(str).astype(float).astype(int).astype(str);d['fov']=d.fov.astype(str).astype(float).astype(int)
 d=d[['pkg','fov','fovAnnotation','diagnosis']].drop_duplicates()
 c=pd.read_csv(I/'Calgary.csv').merge(d,on=['pkg','fov'],validate='1:1');assert len(c)==249 and c.fovAnnotation.nunique()==17
def meta(name):
 s=gzip.open(I/(name+'.gz'),'rt').read()
 return {b[:10]:b for b in s.split('^SAMPLE = ')[1:]}
cal=meta('cal');gs=[]
for (p,k),x in c.groupby(['pkg','sample']):
 opts=[]
 for gsm,txt in cal.items():
  line=next(y for y in txt.splitlines() if 'correspond to this sample' in y)
  if 'Slide'+p[1]+'A FOV' not in line:continue
  r=set()
  for a,b in re.findall(r'(\d+)(?:-(\d+))?',line.split('FOV')[-1].split('correspond')[0]):r.update(range(int(a),int(b or a)+1))
  opts.append((len(set(x.fov)&r),gsm,r))
 n,gsm,r=max(opts)
 assert n==len(x)
 title=re.search(r'!Sample_title = (.*)',cal[gsm])[1]
 typ='Control' if 'control' in title else 'DKD_'+title.split('class ')[1].split(',')[0]
 assert set(x.diagnosis)=={typ}
 gs.append(dict(sample=k,GSM=gsm,geo_title=title))
c=c.merge(pd.DataFrame(gs),on='sample');assert c.GSM.nunique()==17;c.to_csv(I/'Calgary_FOV_labels.csv',index=False)
e=pd.read_csv(I/'Edinburgh.csv')
e['pkg']=e.Slide_ID.map(dict(Biopsy1='E1',Biopsy2='E2',Biopsy3='E3',Nephrectomy='E4'));e['GSM']=e.pkg.map(dict(E1='GSM8020736',E2='GSM8020737',E3='GSM8020738',E4='GSM8020739'))
edi=meta('ed')
def edlabel(s):
 t=re.search(r'!Sample_characteristics_ch1 = (.*)',edi[s])[1]
 return next(v for k,v in [('minimal change','MCD'),('IgA','IgAN'),('pyelonephritis','Pyelo')] if k in t)
e['diagnosis']=e.GSM.map(edlabel)
for k in ['eGFR','Fibrosis_percentage']:e[k]=pd.to_numeric(e[k],errors='coerce')
e.to_csv(I/'Edinburgh_FOV_labels.csv',index=False)
w=pd.read_csv(V/'inputs/W.csv');w['bc']=w['sub'].isin(['b','c'])
r=w.groupby('fov').bc.agg(['sum','size']).rename(columns={'sum':'bc','size':'cells'}).reset_index()
p=pd.read_csv(next((P/'gpx3_spatial_data/Washington_GSE278766').glob('*fov_positions_file.csv.gz'))).rename(columns={'FOV':'fov'})
r=p.merge(r,on='fov',how='left',validate='1:1').fillna(0)
assert len(r)==205
# Fig. S5, PMID article PMC12354045: five spatial patches, 'b' and 'c' tumor-associated.
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import connected_components
n,j=connected_components(cdist(r[['X_mm','Y_mm']],r[['X_mm','Y_mm']])<0.85,directed=False)
print('spatial components',n);r['component']=j+1;print(r.groupby('component').agg({'fov':['min','max','size'],'bc':'sum','cells':'sum'}))
r.to_csv(I/'Washington_positions.csv',index=False)
