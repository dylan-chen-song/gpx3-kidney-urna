"""Exact, within-slide patient permutations for the nine EV-selected genes in the previous figure."""
import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
from pathlib import Path
from itertools import product
root=Path(__file__).resolve().parent
a=pd.read_csv(root/'inputs/EV_concordant_up.csv').set_index('gene',verify_integrity=True)
s=pd.read_csv(root/'inputs/Calgary_patients.csv')
s=s[s.gene.isin(a.index)&s.pkg.isin(['C1','C2','C3'])].copy()
assert len(a)==9 and a.up_in_3.all() and (a.joint_BH<.05).all()
assert len(s)==12*9 and s.keep.all() and (s.total>0).all()
m=s[['sample','pkg','group']].drop_duplicates().sort_values(['pkg','group','sample']).set_index('sample',verify_integrity=True)
assert m['group'].tolist()==['Control','DKD','DKD','DKD']*3
assert m.pkg.tolist()==sorted(['C1','C2','C3']*4)
for name,count in [('CPM','total'),('inside_CPM','inside'),('ex_CPM','retained')]:
    s[name]=s[count]/s.panel_n*1e6
s['extra_pct']=s.retained/s.total*100
cases=list(product(range(4),repeat=3))
results=[];nullrows=[]
for metric in ['CPM','inside_CPM','ex_CPM','extra_pct']:
    mat=s.pivot(index='sample',columns='gene',values=metric).loc[m.index,a.index].to_numpy().reshape(3,4,9)
    # For each block the assigned control and remaining three cases yield one difference.
    d=np.array([np.mean([np.delete(block,j,axis=0).mean(0)-block[j] for block,j in zip(mat,cs)],axis=0) for cs in cases])
    ctrl=mat[:,0].mean(axis=0);dkd=mat[:,1:].mean(axis=(0,1))
    np.testing.assert_allclose(d[0],dkd-ctrl)
    v=d[0] if metric=='extra_pct' else (dkd/ctrl-1)*100
    np.testing.assert_allclose(v,a['shared_'+('extra_pct_delta_pp' if metric=='extra_pct' else metric+'_change_pct')],atol=1e-6)
    extremes=(np.abs(d)>=np.abs(d[0])-1e-10).sum(axis=0)
    for i,gene in enumerate(a.index):
        results.append(dict(gene=gene,metric=metric,control_mean=ctrl[i],DKD_mean=dkd[i],difference=d[0,i],change=v[i],unit='pp' if metric=='extra_pct' else 'percent',extreme=extremes[i],n_perm=len(cases),P=extremes[i]/len(cases)))
    for cs,delta in zip(cases,d):
        nullrows.append({'metric':metric,'controls':'|'.join(m.index[4*k+j] for k,j in enumerate(cs)),**dict(zip(a.index,delta))})
r=pd.DataFrame(results)
r['BH_36']=false_discovery_control(r.P.to_numpy())
r.to_csv(root/'results/tissue_tests.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(nullrows).to_csv(root/'results/null_differences.csv',index=False,encoding='utf-8-sig')
wide=pd.DataFrame(index=a.index)
for k,g in r.groupby('metric',sort=False):
    for key in ['change','P','BH_36']:wide[k+'_'+key]=g.set_index('gene')[key]
wide['EV_joint_BH_10431']=a.joint_BH
wide.to_csv(root/'results/by_gene.csv',encoding='utf-8-sig')
print(wide.round(5).to_string())
print('P<0.05:',sum(r.P<.05),'q<0.05:',sum(r.BH_36<.05))
