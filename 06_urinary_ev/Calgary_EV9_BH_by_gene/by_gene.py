from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import false_discovery_control
D=Path(__file__).resolve().parent
x=pd.read_csv(D/'tissue_tests.csv')
metrics=['CPM','inside_CPM','ex_CPM','extra_pct']
assert len(x)==36 and x.gene.nunique()==9 and (x.groupby('gene').metric.apply(set)==set(metrics)).all()
np.testing.assert_allclose(x.P,x.extreme/x.n_perm)
np.testing.assert_allclose(x.BH_36,false_discovery_control(x.P.values,method='bh'))
x['BH_within_gene_4']=x.groupby('gene',sort=False).P.transform(lambda v:false_discovery_control(v.values,method='bh'))
for gene,v in x.groupby('gene'):
    s=v.sort_values('P')
    np.testing.assert_allclose(s.BH_within_gene_4,np.minimum.accumulate((s.P.values*4/np.arange(1,5))[::-1])[::-1].clip(max=1))
table=x.pivot(index='gene',columns='metric',values='BH_within_gene_4').loc[x.gene.unique(),metrics]
table.to_csv(D/'BH_by_gene.csv',encoding='utf-8-sig')
x.sort_values(['gene','metric']).to_csv(D/'BH_comparison.csv',index=False,encoding='utf-8-sig')
print(table.round(6).to_string())
print(x[x.BH_within_gene_4<.05][['gene','metric','change','P','BH_within_gene_4','BH_36']].to_string(index=False))
