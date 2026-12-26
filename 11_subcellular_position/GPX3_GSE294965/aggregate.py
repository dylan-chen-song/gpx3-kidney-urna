from pathlib import Path
import numpy as np,pandas as pd,os
from scipy.stats import binomtest
from process import stats,call_hivis,meta
p=Path('localization');m=Path('decomp');r=Path('summary');r.mkdir(exist_ok=True)
def read(f):return pd.read_csv(f,dtype={'unit':str})
ready=sorted([f.stem for f in p.glob('*.done')]);N=len(ready)
assert N in (8,9)
print(N,'verified slides')
s=read(p/'SPRAWL.csv');h=read(p/'HiVis.csv')
h=h[h.unit.isin(ready)].copy();s=s[s.unit.isin(ready)].copy()
assert len(h)==N*480*3 and len(s)==N*480*3*4*2
allsets={'available'+str(N):ready,'with_metadata':[k for k in ready if k!='0011186'],'exclude_run1':[k for k in ready if k not in ['0011186','0011762']]}
S=[];H=[]
for lab,ids in allsets.items():
 for scope in range(3):
  x=h[(h.unit.isin(ids))&(h.scope==scope)].groupby('gene',as_index=False)[['nonN','nuc','cells','spots','obs','expected','num','den']].sum()
  x=x.merge(call_hivis(x),on='gene')
  x['MH_OR']=x.num/x.den.where(x.den>0)
  x['excess_pp']=100*(x.obs-x.expected)/x.spots
  x['OR_rank']=x.MH_OR.where(x.spots>=100).rank(ascending=False,method='min')
  H.append(x.assign(unit=lab,scope=scope))
  for (mo,mt),t in s[(s.unit.isin(ids))&(s.scope==scope)].groupby(['mode','metric']):
   y=t.groupby('gene',as_index=False)[['cells','spots','score_sum','variance','mid_sum']].sum()
   S.append(stats(y).assign(unit=lab,scope=scope,mode=mo,metric=mt))
def stability(items,keys,val):
 a=items.copy();a['run']=a.unit.map(meta.experiment_uuid)
 b=a.pivot(index=keys,columns='unit',values=val)
 g=a.groupby(keys+['run'])[val].mean().unstack()
 n=g.count(axis=1);pos=(g>0).sum(axis=1)
 t=pd.DataFrame(dict(endpoint=val,slides=b.count(axis=1),positive=(b>0).sum(axis=1),minimum=b.min(axis=1),maximum=b.max(axis=1),runs=n,run_positive=pos,run_avg=g.mean(axis=1),run_min=g.min(axis=1),run_max=g.max(axis=1))).reset_index()
 t['run_sign_p']=[binomtest(int(i),5).pvalue if j==5 else np.nan for i,j in zip(pos,n)]
 from statsmodels.stats.multitest import multipletests
 t['run_BH_q']=t.groupby(keys[:-1]).run_sign_p.transform(lambda v:pd.Series(multipletests(v.dropna(),method='fdr_bh')[1],index=v.dropna().index) if v.notna().any() else np.nan)
 return t
t=pd.concat([stability(h,['scope','gene'],v) for v in ['log2fc','excess_pp']]+[stability(s,['scope','metric','mode','gene'],'score')])
t.to_csv(r/'run_consistency.csv',index=False)
hh=pd.concat([h,*H]);ss=pd.concat([s,*S])
hh.to_csv(r/'HiVis_panel.csv.gz',index=False);ss.to_csv(r/'SPRAWL_panel.csv.gz',index=False)
v=hh[hh.gene=='GPX3'].copy()
for col in ['pval','qval']:v[col]=v[col].replace(0,np.nan)
z=ss[(ss.gene=='GPX3')&(ss.metric=='Peripheral')]
for mode,tag in [(0,'Peripheral'),(3,'inside')]:
 w=z[z['mode']==mode][['unit','scope','score','cells','rank','eligible','neglog10q']].rename(columns={q:tag+'_'+q for q in ['score','cells','rank','eligible','neglog10q']})
 v=v.merge(w,on=['unit','scope'],validate='1:1')
v.to_csv(r/'GPX3_Hamburg.csv',index=False)
print(v[v.scope==1][['unit','FC','display_rank','MH_OR','excess_pp','Peripheral_score','Peripheral_rank','inside_score']].round(4).to_string(index=False))
print(t.query('gene=="GPX3" and scope==1 and (mode!=mode or (metric=="Peripheral" and mode==0))').round(4).to_string(index=False))
def probs(x):
 x=x.copy();x["p_expected"]=x.allEligible_exp/x.allEligible_cells;x["p_expected_paired"]=x.paired_exp/x.cells;x['p_all']=x.all_win/x.cells;x['p_nonN']=x.nonN_win/x.cells
 if 'nuclear_win' in x:x['p_nuc']=x.nuclear_win/x.nuclear_cells
 if 'allEligible_win' in x:x['p_unrestricted']=x.allEligible_win/x.allEligible_cells
 x["residual_pp"]=100*(x.p_unrestricted-x.p_expected)
 x["nonN_delta_pp"]=100*(x.p_nonN-.5)
 return x
a=pd.concat([read(m/(n+'.csv')) for n in ready+['C1','C2','C3','C4']])
probs(a).to_csv(r/'distance_units.csv',index=False)
a2=pd.concat([a]+[a[a.unit.isin(ids)].assign(platform=k) for k,ids in allsets.items() if k!='available'+str(N)])
z=probs(a2.groupby(['platform','scope','panel','strict'],as_index=False).sum(numeric_only=True))
z.to_csv(r/'distance_summary.csv',index=False)
print(z.query('scope==1 and strict==0')[['platform','panel','cells','p_all','p_nonN','p_nuc']].round(5).to_string(index=False))
auth=pd.concat([read(q) for q in m.glob('author_*.csv')])
g=probs(auth.groupby(['cohort','side','strict','sample'],as_index=False).sum(numeric_only=True)); g.to_csv(r/'author_samples.csv',index=False)
y=probs(auth.groupby(['cohort','side','strict'],as_index=False).sum(numeric_only=True))
y.to_csv(r/'author_summary.csv',index=False);print(y[['cohort','side','strict','cells','p_all','p_nonN']].round(5).to_string(index=False))
