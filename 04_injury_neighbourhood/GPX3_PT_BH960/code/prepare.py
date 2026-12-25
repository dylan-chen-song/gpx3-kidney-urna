from pathlib import Path
import pandas as pd,numpy as np
D=Path(__file__).resolve().parents[1];I=D/'inputs';R=D/'results'
q=pd.read_parquet(I/'field_counts.parquet')
g=pd.read_csv(I/'gates.csv.gz');g=g[g.pkg.isin(q.pkg.unique())]
assert len(g.pkg.unique())==8 and not g.duplicated(['pkg','gene']).any()
shared=g.groupby('gene').pkg.nunique().eq(8)
genes=shared[shared].index
assert len(genes)==960 and set(genes)==set(pd.read_csv(I/'rank_960.csv').gene)
q=q.merge(g[['pkg','j','gene','keep']],on=['pkg','j'],validate='m:1')
q=q[q.gene.isin(genes)].copy()
q['study']=np.where(q.pkg.str.startswith('C'),'Calgary','Edinburgh')
idx=['study','pkg','sample','gene','keep']
v=q.groupby(idx+['arm'],as_index=False)[['total','matched','observed','expected']].sum()
assert (v.matched>0).all()
v['excess_pp']=100*(v.observed-v.expected)/v.total
s=v.pivot(index=idx,columns='arm',values='excess_pp').reset_index()
s['delta_pp']=s.high-s.low
prev=pd.read_csv(I/'all_gene_patient_pairs.csv')
ref=prev[prev.gene.isin(genes)].set_index(idx)
for k,h in [('delta_pp','delta_pp'),('low','ref_excess_pp'),('high','inj_excess_pp')]:
 err=(s.set_index(idx)[k]-ref[h]).abs()
 assert err.notna().all() and err.max()<1e-8
assert len(s)==28800 and not s.duplicated(['sample','gene']).any()
assert s.groupby('gene').size().eq(30).all()
s.to_csv(R/'pairs.csv',index=False,float_format='%.17g')
print(s.groupby('study').agg(genes=('gene','nunique'),patients=('sample','nunique'),rows=('delta_pp','size')))
