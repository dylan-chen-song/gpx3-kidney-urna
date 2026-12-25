"""Exploratory, gene-level comparisons. Each EV study gets equal weight in the rank summary."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import rankdata, spearmanr, false_discovery_control
D=Path(__file__).resolve().parent
R=D/'results';R.mkdir(exist_ok=True)
def save(tb,name):
    tb.to_csv(R/(name+'.csv'),index=False,float_format='%.12g',encoding='utf-8-sig')
T=pd.read_csv(D/'inputs/all_989.csv').set_index('symbol',verify_integrity=True)
E=pd.read_csv(D/'inputs/EV_common.csv').set_index('gene',verify_integrity=True)
S=['Dwivedi','Zhao','Zhu']
evfc=[s+'_log2FC' for s in S]
features=['CPM_log2FC','inside_CPM_log2FC','ex_CPM_log2FC','inside_pct_delta_pp','extra_pct_delta_pp']
designs={'same_slide':'shared_','all_biopsies':''}
assert len(T)==989 and len(E)==10431 and (T.pass_full==4).sum()==240
matched=T.index[T.EV_complete]
assert set(matched)==set(T.index)&set(E.index) and len(matched)==393
assert np.allclose(T.loc[matched,evfc],E.loc[matched,evfc])
a=E.loc[matched,[*evfc,*[s+'_FC' for s in S],'joint_BH','joint_Z','up_in_3','joint_sig_up']].join(T[['set9','set127','pass_full']+[p+f for p in designs.values() for f in features]])
a.index.name='gene'
a['EV_3up_BH05']=a.up_in_3 & a.joint_sig_up
assert (a.EV_3up_BH05==((a[evfc]>0).all(axis=1)&(a.joint_BH<.05)&(a.joint_Z>0))).all()
for p in designs.values():
    a.loc[a.pass_full!=4,[p+'ex_CPM_log2FC',p+'extra_pct_delta_pp']]=np.nan
    for f in features[:3]:a[p+f.replace('log2FC','change_pct')]=100*np.expm1(a[p+f]*np.log(2))
def ev_score(t):
    return (rankdata(t[evfc].to_numpy(),axis=0)-.5).mean(axis=1)*100/len(t)
a['EV_rank_393']=ev_score(a)
save(a.reset_index(),'matched_393')
b=a[a.pass_full==4].copy();b['EV_rank_144']=ev_score(b)
assert len(b)==144 and b[features].notna().all().all()
rows=[];checks=[];pairs=[]
for label,p in designs.items():
    for f in features:
        r,pval=spearmanr(b[p+f],b.EV_rank_144)
        row=dict(design=label,measure=f,n=144,rho=r,p_two_sided=pval)
        for s in S:row[s+'_rho']=spearmanr(b[p+f],b[s+'_log2FC']).statistic
        rows.append(row)
        if not f.startswith('ex'):
            checks.append(dict(design=label,measure=f,n=393,descriptive_rho=spearmanr(a[p+f],a.EV_rank_393).statistic))
        for g in features[features.index(f)+1:]:
            pairs.append(dict(design=label,first=f,second=g,rho=spearmanr(b[p+f],b[p+g]).statistic))
    b[label+'_all_three_tissue_down']=(b[[p+f for f in features[:3]]]<0).all(axis=1)
    b[label+'_extra_down']=b[p+'ex_CPM_log2FC']<0
res=pd.DataFrame(rows)
res['BH_5_per_design']=res.groupby('design').p_two_sided.transform(lambda v:false_discovery_control(v.to_numpy()))
save(res,'associations');save(pd.DataFrame(checks),'wider_overlap');save(pd.DataFrame(pairs),'tissue_pairs')
b=b.sort_values('EV_rank_144',ascending=False)
save(b.reset_index(),'matched_144')
c=b.loc[b.EV_3up_BH05].sort_values(['same_slide_all_three_tissue_down','same_slide_extra_down','shared_CPM_log2FC'],ascending=[False,False,True])
save(c.reset_index(),'EV_concordant_up')
print(res.round(5).to_string(index=False))
print(c[['set9','set127','shared_CPM_change_pct','shared_inside_CPM_change_pct','shared_ex_CPM_change_pct','shared_extra_pct_delta_pp','Dwivedi_FC','Zhao_FC','Zhu_FC','joint_BH']].round(4).to_string())
print('same sign checks',c.same_slide_all_three_tissue_down.equals(c.all_biopsies_all_three_tissue_down),c.same_slide_extra_down.equals(c.all_biopsies_extra_down))
print('wider',pd.DataFrame(checks).round(4).to_string(index=False))
