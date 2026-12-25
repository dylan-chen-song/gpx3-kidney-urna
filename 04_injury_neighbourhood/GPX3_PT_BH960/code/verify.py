from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control,rankdata
from functools import lru_cache
D=Path(__file__).resolve().parents[1];R=D/'results';I=D/'inputs'
def csv(t,n):t.to_csv(R/(n+'.csv'),index=False,encoding='utf-8-sig',float_format='%.15g')
@lru_cache(None)
def signed_sums(r):
 vals=np.zeros(1,dtype=np.int32)
 for i in r:vals=np.r_[vals-i,vals+i]
 return np.sort(abs(vals))
def exact(d):
 d=d[d!=0];r=(2*rankdata(abs(d))).astype(int);u=signed_sums(tuple(sorted(r)))
 return (len(u)-u.searchsorted(abs(r@np.sign(d))))/len(u)
a=pd.read_csv(R/'pairs.csv',float_precision='round_trip')
old=pd.read_csv(I/'rank_960.csv').set_index('gene')
prior=pd.read_csv(I/'previous_GPX3.csv').query('metric=="excess_pp"').set_index('study')
v=old[['rank_by_drop','median_delta_pp','down','passed','all_pass']].rename(columns={'rank_by_drop':'rank_drop_30','median_delta_pp':'median_delta_30_pp','down':'down_30','passed':'passed_8'})
checks=[];summary=[]
for st in ['Calgary','Edinburgh']:
 res=pd.read_csv(R/(st+'_960.csv')).set_index('gene').sort_index()
 m=a[a.study==st].pivot(index='gene',columns='sample',values='delta_pp').loc[res.index]
 assert len(res)==960 and m.notna().all().all()
 p=np.array([exact(d) for d in m.to_numpy()])
 q=false_discovery_control(p,method='bh')
 for x,y in [(res.p_exact,p),(res.BH,q),(res.median_delta_pp,m.median(axis=1))]:assert np.allclose(x,y,rtol=1e-12,atol=1e-13)
 assert np.allclose(res.loc['GPX3','p_exact'],prior.loc[st,'p_exact'],rtol=1e-11,atol=1e-15)
 assert np.array_equal(res.sig_down,(q<.05)&(m.median(axis=1)<0))
 assert np.array_equal(res.sig_down,(q<.05)&(res.Wminus>res.Wplus))
 assert np.array_equal(res.down,(m<0).sum(axis=1))
 assert np.array_equal(res.BH_rank,rankdata(q,method='min'))
 assert np.array_equal(res.median_delta_pp_rank,rankdata(m.median(axis=1),method='min'))
 checks.append(pd.DataFrame(dict(study=st,gene=res.index,p_check=p,BH_check=q,p_error=abs(res.p_exact.values-p),BH_error=abs(res.BH.values-q))))
 rec=res.loc['GPX3']
 summary.append(dict(study=st,n=m.shape[1],tested=len(m),sig_down=res.sig_down.sum(),GPX3_raw_P=rec.p_exact,GPX3_BH=rec.BH,
   GPX3_BH_rank=rec.BH_rank,tied_BH=rec.BH_ties,tied_BH_down=(res.BH.eq(rec.BH)&res.sig_down).sum(),GPX3_delta_pp=rec.median_delta_pp,GPX3_drop_rank=rec.median_delta_pp_rank))
 v=v.join(res.add_prefix(st+'_'),validate='1:1')
v['both_down']=v.Calgary_sig_down&v.Edinburgh_sig_down
assert (v.Calgary_passed_packages+v.Edinburgh_passed_packages==v.passed_8).all()
v=v.sort_values('rank_drop_30').reset_index()
h=v[v.both_down].copy()
assert h.down_30.eq(30).sum()==7
g=pd.read_csv(I/'gates.csv.gz');g=g[g.pkg.str.match('^[CE][1-4]$')]
v['not_passed']=v.gene.map(g[~g.keep].groupby('gene').pkg.agg(','.join)).fillna('')
h=v[v.both_down].copy()
for st in ['Calgary','Edinburgh']:
 h[st+'_rank_drop_in_overlap']=h[st+'_median_delta_pp'].rank(method='min').astype(int)
csv(v,'joint_960');csv(h,'both_down');csv(pd.DataFrame(summary),'summary');csv(pd.concat(checks),'verification')
cols=['gene','rank_drop_30','median_delta_30_pp','down_30','passed_8','not_passed']
for st in ['Calgary','Edinburgh']:cols += [st+'_'+f for f in ['down','median_delta_pp','p_exact','BH','BH_rank','median_delta_pp_rank','rank_drop_in_overlap']]
csv(h[cols],'both_down_short')
print(pd.DataFrame(summary).to_string(index=False));print(h.loc[~h.all_pass,['gene','not_passed']])
print(h[cols].head(10).round(5).to_string(index=False));print(pd.concat(checks)[['p_error','BH_error']].max())
