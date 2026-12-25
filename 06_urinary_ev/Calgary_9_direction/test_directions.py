"""Two-sided direction-count test, moving a patient's nine genes together."""
from pathlib import Path
import itertools as it
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
base=Path(__file__).resolve().parent
out=base/'results';out.mkdir(exist_ok=True)
genes=pd.read_csv(base/'inputs/genes_9.csv').query('selected==1').gene.tolist()
s=pd.read_csv(base/'inputs/Calgary_patients.csv')
s=s.loc[s.gene.isin(genes)].copy()
assert len(genes)==9 and len(s)==9*17 and s.keep.all() and s.total.min()>0
s['extra_CPM']=s.retained*1e6/s.panel_n
np.testing.assert_allclose(s.extra_pct,s.retained*100/s.total)
meta=s[['sample','group','pkg']].drop_duplicates().set_index('sample',verify_integrity=True)
assert meta.groupby('pkg').group.value_counts().to_dict()=={**{(f'C{k}',g):n for k in [1,2,3] for g,n in [('Control',1),('DKD',3)]},('C4','DKD'):5}
rows=[];changes=[];perms=[]
for mode in ['within_slide','all_unstratified']:
    m=meta[meta.pkg!='C4'] if mode=='within_slide' else meta
    labels=m.group.eq('Control').to_numpy()
    combos=it.product(*(np.where(m.pkg==c)[0] for c in ['C1','C2','C3'])) if mode=='within_slide' else it.combinations(range(len(m)),3)
    ix=np.array(list(combos))
    masks=np.zeros((len(ix),len(m)),bool)
    masks[np.arange(len(ix))[:,None],ix]=True
    obs,=np.flatnonzero((masks==labels).all(axis=1))
    for measure in ['extra_CPM','extra_pct']:
        x=s.pivot(index='sample',columns='gene',values=measure).loc[m.index,genes].to_numpy()
        # For the three balanced slides, arm means = equally weighted means of slide-specific arm means.
        diff=(~masks)@x/(len(m)-3)-masks@x/3
        assert (abs(diff)>1e-10).all()
        count=(diff>0).sum(axis=1)
        stat=abs(2*count-len(genes))
        extreme=(stat>=stat[obs]).sum()
        rows.append(dict(design=mode,measure=measure,DKD=len(m)-3,control=3,n_higher=count[obs],n_lower=9-count[obs],extreme=extreme,permutations=len(ix),P=extreme/len(ix)))
        for gene,ctrl,dkd,d in zip(genes,x[labels].mean(0),x[~labels].mean(0),diff[obs]):
            changes.append(dict(design=mode,measure=measure,gene=gene,control=ctrl,DKD=dkd,delta=d))
        for j,cs in enumerate(ix):
            perms.append(dict(design=mode,measure=measure,control_samples='|'.join(m.index[cs]),observed=j==obs,n_higher=count[j],absolute_net_direction=stat[j]))
res=pd.DataFrame(rows)
res['BH_within_design']=res.groupby('design').P.transform(lambda p:false_discovery_control(p.to_numpy()))
print(res.to_string(index=False))
print(pd.DataFrame(changes).pivot(index='gene',columns=['design','measure'],values='delta').round(3).to_string())
for name,t in [('direction_tests',res),('gene_changes',pd.DataFrame(changes)),('exact_permutations',pd.DataFrame(perms))]:
    t.to_csv(out/(name+'.csv'),index=False,encoding='utf-8-sig')
