from pathlib import Path
import numpy as np,pandas as pd
D=Path(__file__).resolve().parents[1];I=D/'inputs';R=D/'results'
a=pd.read_csv(I/'reference_counts.csv.gz')
a['density']=a.pairs/a.centers/(np.pi*(2*a.um-1))
b=pd.read_csv(I/'published.csv')
sets=dict(Inflammatory=['ICAM1','CXCL1','CCL2','MMP7'],Myofibroblast=['COL1A1','COL3A1','PDGFRA'],Monocyte=['CD14','LYZ','S100A9'],cDC=['HLA-DQA1','ITGAX','CLEC10A'])
dfs=[]
for name in ['script','all_50k','all_10k']:
 if name=='script':
  u=a[a.image=='nephrectomy_1'].copy()
  u['density']*=0.5 # 4 nephrectomy, 3 biopsy plus zoom1 retaining last 0.12
  z=u.groupby(['label','gene','um']).density.sum()
 else:
  u=a[a.scale==np.where(a.image.str.startswith('n'),.18,.12)]
  z=u.groupby(['label','gene','um']).density.mean()
 z=np.log2(1+z.unstack('label'))
 z=z.div(z['R10k' if name=='all_10k' else 'R50k'],axis=0)
 z.reset_index().assign(run=name).to_csv(R/('reference_genes_'+name+'.csv'),index=False)
 for panel,genes in sets.items():
  y=z.loc[genes].groupby(level=1).mean()
  for state in ['Healthy','Injured','Inflammatory']:
   suffix='' if state=='Healthy' else ' '+state
   val=(y['PT'+suffix]+y['LOH-DCT'+suffix])/2
   dfs.extend((name,panel,state,i,v) for i,v in val.items())
out=pd.DataFrame(dfs,columns=['run','panel','state','um','computed']).merge(b,validate='m:1')
out['abs_diff']=abs(out.computed-out.published)
out['published_scale_check']=out.computed*np.where(out.panel=='Monocyte',3.,1.)
out['abs_diff_scale_check']=abs(out.published_scale_check-out.published)
out.to_csv(R/'figure4g_verification.csv',index=False)
for k,g in out.groupby('run'):
 print(k,len(g),g.abs_diff.max(),g.abs_diff.mean(),(g.abs_diff<1e-8).sum(),g.computed.corr(g.published));print(g.head(2))
