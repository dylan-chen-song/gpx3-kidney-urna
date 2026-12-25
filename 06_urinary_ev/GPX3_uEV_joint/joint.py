"""Exploratory cross-study aggregation of frozen urinary EV contrasts."""
from pathlib import Path
from itertools import combinations,islice
import math
import pandas as pd
import numpy as np
from scipy.stats import norm, false_discovery_control as bh, rankdata, spearmanr

base=Path(__file__).resolve().parent
inp=base/'inputs'; out=base/'results'; out.mkdir(exist_ok=True)
studies=['Dwivedi','Zhao','Zhu']
def save(x,file):
    x.to_csv(out/(file+'.csv'),index=False,encoding='utf-8-sig',float_format='%.12g')
ev=pd.read_csv(inp/'EV_for_later_comparison.csv').set_index('gene',verify_integrity=True)
tissue=pd.read_csv(inp/'all_989.csv').set_index('symbol',verify_integrity=True)[['n_positive','full_pp','pass_full','tissue_FC','extra_pct_delta_pp','set9','set127']]
assert tissue.loc[tissue.pass_full!=4,'tissue_FC'].isna().all()
fc=[s+'_log2FC' for s in studies]; ps=[s+'_p' for s in studies]
assert (ev[ps].count(axis=1)==ev.n_tested).all() and ev[ps].isna().equals(ev[fc].isna().set_axis(ps,axis=1))
assert len(ev)==18872
a=ev[ev.n_tested==3].copy()
p=a[ps].to_numpy(); effect=a[fc].to_numpy()
assert ((p>0)&(p<=1)).all() and np.isfinite(effect).all()
z=np.sign(effect)*norm.isf(p/2)
for j,s in enumerate(studies): a[s+'_Z']=z[:,j]
a['joint_Z']=z.sum(axis=1)/np.sqrt(3)
a['joint_P']=2*norm.sf(abs(a.joint_Z))
a['joint_BH']=bh(a.joint_P.to_numpy())
a['joint_sig_up']=(a.joint_BH<.05)&(a.joint_Z>0)
a['up_in_3']=(effect>0).all(axis=1)
assert (a.up_in_3==(a.direction_3=='up')).all()
a=a.join(tissue)
save(a.sort_values('joint_P').reset_index(),'EV_common')
print('common genes',len(a),'sig up',a.joint_sig_up.sum())
def permutation(r,selected,exact):
    # r is the sum of twice the three midranks. All comparisons are integers.
    n=len(r); k=int(selected.sum()); offset=k*r.sum()
    target=abs(n*r[selected].sum()-offset)
    def count(ix):
        return (abs(n*r[ix].sum(axis=1)-offset)>=target).sum()
    extreme=0
    if exact:
        it=combinations(range(n),k)
        while batch:=list(islice(it,50000)):
            extreme+=count(np.array(batch,dtype=int))
        draws=math.comb(n,k)
        return extreme/draws,draws,extreme
    rng=np.random.default_rng(20261219); draws=500000
    for _ in range(draws//2000):
        idx=np.argpartition(rng.random((2000,n)),k-1,axis=1)[:,:k]
        extreme+=count(idx)
    return (extreme+1)/(draws+1),draws,extreme
rows=[]
for size,bg in [(9,82),(127,441)]:
    panel=pd.read_csv(inp/f'genes_{size}.csv').set_index('symbol',verify_integrity=True)
    assert len(panel)==bg and panel.selected.sum()==size
    assert set(panel.index[panel.selected==1])==set(tissue.index[tissue['set'+str(size)]==1])
    q=panel[['selected']].join(ev).join(a[a.columns.difference(ev.columns.union(tissue.columns))]).join(tissue)
    assert (q.loc[q.n_tested.notna(),'in'+str(size)].astype(int)==q.loc[q.n_tested.notna(),'selected']).all()
    q['n_tested']=q.n_tested.fillna(0).astype(int)
    matched=q[q.n_tested==3].copy(); sel=matched.selected.to_numpy()==1
    k=int(sel.sum()); b=len(sel)-k
    ranks=rankdata(matched[fc].to_numpy(),axis=0)
    u=ranks[sel].sum(axis=0)-k*(k+1)/2
    auc=u/(k*b)
    for i,c in enumerate(fc):
        diff=matched.loc[sel,c].to_numpy()[:,None]-matched.loc[~sel,c].to_numpy()[None,:]
        assert np.isclose(auc[i],(np.mean(diff>0)+.5*np.mean(diff==0)))
        q.loc[matched.index,studies[i]+'_rank']=ranks[:,i]
    raw,d,ext=permutation(np.rint(2*ranks.sum(axis=1)).astype(int),sel,size==9)
    rows.append(dict(panel=size,eligible=bg,complete_selected=k,complete_other=b,
        **dict(zip(studies,auc)),mean_concordance=auc.mean(),two_sided_P=raw,
        method='exact' if size==9 else 'Monte Carlo',draws=d,extreme=ext))
    q.index.name='gene'
    save(q.reset_index(),f'eligible_{size}')
    hits=q[q.selected==1].sort_values(['joint_P','n_tested'],ascending=[True,False])
    save(hits.reset_index(),f'candidates_{size}')
    print(size,'joint up',hits.joint_sig_up.sum(),'joint down',((hits.joint_BH<.05)&(hits.joint_Z<0)).sum())
    print(hits.loc[(hits.joint_BH<.05)|(size==9),['tissue_FC','Dwivedi_FC','Zhao_FC','Zhu_FC','joint_Z','joint_P','joint_BH','up_in_3']].to_string())
sets=pd.DataFrame(rows)
sets['BH']=bh(sets.two_sided_P.to_numpy())
save(sets,'joint_sets'); print(sets.to_string(index=False))
t=a.loc[a.tissue_FC.notna()].copy()
assert (t.pass_full==4).all()
t['EV_mean_percentile']=100*(rankdata(t[fc].to_numpy(),axis=0)-.5).mean(axis=1)/len(t)
rho=spearmanr(t.tissue_FC,t.EV_mean_percentile).statistic
save(t.sort_values('EV_mean_percentile',ascending=False).reset_index(),'Calgary_matched')
save(pd.DataFrame([dict(n=len(t),Spearman_rho=rho)]),'Calgary_descriptive')
print('Calgary',len(t),rho)
