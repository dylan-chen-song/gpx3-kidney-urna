from pathlib import Path
import numpy as np,pandas as pd,hashlib
from scipy.stats import t as student
P=Path(__file__).resolve().parents[1];R=P/'results';I=P/'inputs';W=P/'intermediate'
assert hashlib.sha256((P/'PLAN.md').read_bytes()).hexdigest()=='eb561586a1c02e1bddf24b85f0b876ea1f4f466fcfe11136ab93423b54946271'
u=pd.read_csv(R/'All_EV_long.csv');s=pd.read_csv(R/'Summary.csv')
assert len(u)==s.tested.sum() and not u.duplicated(['study','gene']).any() and ((u.p>=0)&(u.p<=1)).all()
assert np.allclose(u.FC,2**u.log2FC)
for r in s.itertuples():
 t=u[u.study==r.study].sort_values('p');assert len(t)==r.tested
 assert np.allclose(t.BH,np.minimum.accumulate((t.p.values*len(t)/np.arange(1,len(t)+1))[::-1])[::-1].clip(max=1))
 assert (t.BH<.05).sum()==r.BH05
 if r.study in ('Zhu','UC','Storage','ZhuHC'):
  q=pd.read_csv(W/(r.study+'_QC.csv'));assert len(q)==r.n_case+r.n_ctrl
  raw=pd.read_csv(W/(('Zhu' if r.study=='ZhuHC' else r.study)+'.tsv.gz'),sep='\t',index_col=0)
  assert np.allclose(raw.loc[t.gene,q.id].sum(),q.library_before_TMM)
  assert np.allclose(raw.loc['GPX3',q.id].values*1e6/(q.library_before_TMM*q.TMM),q.GPX3_CPM)
d=pd.read_csv(R/'Dwivedi.csv');assert np.allclose(np.minimum(d.p*10596,1),d.reported_Bonferroni) and (d.Bonferroni<.05).sum()==13
m=pd.read_csv(W/'Zhao_meta.csv');x=np.array([np.ones(len(m)),m.group.eq('DN'),m.age,m.sex.eq('male')],float).T
a=pd.read_csv(W/'Zhao.tsv.gz',sep='\t',index_col=0);coef=np.linalg.lstsq(x,a[m.id].values.T,rcond=None)[0][1]
assert np.allclose(coef,pd.read_csv(R/'Zhao.csv').set_index('gene').loc[a.index,'log2FC'])
v=pd.read_csv(R/'Common_3.csv');assert len(v)==10431 and v.n_BH05.max()==2
for name,size in [('Candidates_127',127),('Strict_9',9),('Paper_13',13)]:
 f=pd.read_csv(R/(name+'.csv'));assert len(f)==size and f.gene.is_unique
print('PASS: locked methods, labels, counts and normalization, array coefficient reconstruction, multiplicity, comparison tables.')
