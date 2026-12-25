"""Run with path to directory containing author/ from author.R and Figure4.xlsx."""
import pandas as pd,numpy as np,sys,openpyxl
from scipy.spatial import cKDTree
from pathlib import Path
D=Path(__file__).resolve().parents[1];I=D/'inputs';w=Path(sys.argv[1])
ws=openpyxl.load_workbook(w/'Figure4.xlsx',read_only=True,data_only=True)['Figure 4g']
raw=list(ws.values);s=[]
for i,k in enumerate(['Inflammatory','Myofibroblast','Monocyte','cDC']):
 print(k,raw[0][4*i])
 for row in raw[2:]:
  state,dist,v=row[i*4:i*4+3];s.append([k,state.split()[0],int(dist),float(v)])
pd.DataFrame(s,columns=['panel','state','um','published']).to_csv(I/'published.csv',index=False)
genes='ICAM1 CXCL1 CCL2 MMP7 COL1A1 COL3A1 PDGFRA CD14 LYZ S100A9 CLEC10A HLA-DQA1 ITGAX GPX3'.split()
labels=['PT','PT Injured','PT Inflammatory','LOH-DCT','LOH-DCT Injured','LOH-DCT Inflammatory','R50k','R10k']
allcounts=[];q=[]
for fn in sorted((w/'author').glob('*_centers.csv')):
 image=fn.name[:-12];a=pd.read_csv(fn)
 xy=np.fromfile(w/'author'/f'{image}_centers.bin').reshape(2,-1).T
 assert np.allclose(xy,a[['x','y']])
 masks=np.stack([a.label.eq(t).to_numpy() for t in labels[:6]]+[a.rand.gt(0).to_numpy(),a.rand.between(1,10000).to_numpy()])
 sel=masks.any(axis=0);tree=cKDTree(xy[sel]);m=masks[:,sel]
 for g in genes:
  pts=np.fromfile(w/'author'/f'{image}_{g}.bin').reshape(2,-1).T
  q.append([image,g,len(pts),len(xy)])
  scales=[.12,.18] if image=='nephrectomy_1' else ([.18] if image.startswith('n') else [.12])
  H=np.zeros((len(scales),len(labels),50),dtype=np.int64)
  for k in range(0,len(pts),25000):
   d=tree.sparse_distance_matrix(cKDTree(pts[k:k+25000]),50/min(scales)+1e-9,output_type='ndarray')
   for j,u in enumerate(scales):
    b=np.maximum(0,np.ceil(d['v']*u).astype(int)-1)
    for h,mask in enumerate(m):
     H[j,h]+=np.bincount(b[mask[d['i']]],minlength=50)[:50]
  for j,u in enumerate(scales):
   for h,label in enumerate(labels):
    allcounts.extend((image,g,u,label,m[h].sum(),l+1,c) for l,c in enumerate(H[j,h]))
 print(image, m.sum(1),flush=True)
pd.DataFrame(q,columns=['image','gene','molecules_in_object','centers']).to_csv(I/'object_inventory.csv',index=False)
pd.DataFrame(allcounts,columns=['image','gene','scale','label','centers','um','pairs']).to_csv(I/'reference_counts.csv.gz',index=False)
