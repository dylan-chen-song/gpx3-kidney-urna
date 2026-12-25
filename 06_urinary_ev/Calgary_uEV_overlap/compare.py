from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,fisher_exact,spearmanr,false_discovery_control
D=Path(__file__).resolve().parent
I=D/'inputs';R=D/'results';R.mkdir(exist_ok=True)
evs=['Dwivedi','Zhao','Zhu']
def read(f):
 a=pd.read_csv(I/f,keep_default_na=False,na_values=[''])
 assert 'GPX3' in set(a.gene)
 return a
def write(a,n):
 if 'gene' in a:
  assert 'GPX3' in set(a.gene)
  a=a.sort_values('gene',key=lambda v:v.replace({'GPX3':'!GPX3'}))
 a.to_csv(R/(n+'.csv'),index=False,encoding='utf-8-sig',float_format='%.10g')
a=read('panel.csv');ev=read('EV_for_later_comparison.csv').rename(columns={'gene':'symbol'})
assert len(a)==989 and a.symbol.is_unique and ev.symbol.is_unique
s=read('Calgary_patients.csv');assert len(s)==989*17
for m in ['inside','retained']:s[m+'_CPM']=s[m]/s.panel_n*1e6
s['ex_CPM']=s.retained_CPM
for n,count,bg in [(127,127,441),(9,9,82)]:
 x=read(f'genes_{n}.csv');assert len(x)==bg and x.selected.sum()==count and set(x.symbol)<=set(a.symbol)
 assert set(x[x.selected==1].symbol)==set(a.loc[a['set'+str(n)]==1,'symbol'])
 a['eligible'+str(n)]=a.symbol.isin(x.symbol)
a=a.merge(ev.drop(columns=['in9','in127']),how='left',on='symbol',validate='1:1')
for label,t in [('',s),('shared_',s[s.pkg!='C4'])]:
 y=t.groupby(['gene','group'])[['CPM','inside_CPM','ex_CPM','extra_pct','inside_pct']].mean().unstack()
 for c in ['CPM','inside_CPM','ex_CPM','extra_pct','inside_pct']:
  v=y[c]
  for g in ['Control','DKD']:a[label+c+'_'+g]=a.gene.map(v[g])
  if c.endswith('pct'):a[label+c+'_delta_pp']=a.gene.map(v.DKD-v.Control)
  else:a[label+c+'_log2FC']=a.gene.map(np.log2(v.DKD.where(v.DKD>0)/v.Control.where(v.Control>0)))
a['EV_complete']=a[[k+'_log2FC' for k in evs]].notna().all(axis=1)
a['EV_all_up']=a[[k+'_log2FC' for k in evs]].gt(0).all(axis=1).where(a.EV_complete)
a['up_signif_count']=sum((a[k+'_log2FC']>0)&(a[k+'_BH']<.05) for k in evs)
a['down_signif_count']=sum((a[k+'_log2FC']<0)&(a[k+'_BH']<.05) for k in evs)
a['matched_all_slides']=a.pass_full==4
a['n_tested']=a.n_tested.fillna(0).astype(int)
assert (a.n_tested==a[[k+'_log2FC' for k in evs]].notna().sum(axis=1)).all()
assert (a.loc[a.EV_complete,'EV_all_up']==a.loc[a.EV_complete,'direction_3'].eq('up')).all()
assert set(s.groupby('gene').keep.all().loc[lambda d:d].index)==set(a.query('matched_all_slides').gene)
a['tissue_FC']=np.exp2(a.ex_CPM_log2FC).where(a.matched_all_slides)
a['tissue_shared_FC']=np.exp2(a.shared_ex_CPM_log2FC).where(a.matched_all_slides)
write(a,'all_989');write(a[a.set127==1],'candidates_127');write(a[a.set9==1],'strict_9')
tests=[]
for n in [127,9]:
 y=a[a['eligible'+str(n)]]
 for ev in evs+['all_three']:
  if ev=='all_three':
   xx=y[y.EV_complete];c=xx[xx['set'+str(n)]==1];b=xx[xx['set'+str(n)]==0]
   u=int(c.EV_all_up.sum());v=int(b.EV_all_up.sum())
   stat,p=fisher_exact([[u,len(c)-u],[v,len(b)-v]])
   tests.append([n,ev,len(c),len(b),u,v,None,None,'odds_ratio',stat,p])
  else:
   key=ev+'_log2FC';xx=y.dropna(subset=[key]);c=xx.loc[xx['set'+str(n)]==1,key];b=xx.loc[xx['set'+str(n)]==0,key]
   stat,p=mannwhitneyu(c,b,alternative='two-sided',method='asymptotic')
   tests.append([n,ev,len(c),len(b),sum(c>0),sum(b>0),2**c.median(),2**b.median(),'prob_higher',stat/len(c)/len(b),p])
tt=pd.DataFrame(tests,columns='set cohort n_candidate n_other up_candidate up_other medianFC_cand medianFC_other effect statistic P'.split())
tt['BH_q']=false_discovery_control(tt.P)
write(tt,'enrichment');print(tt.round(5).to_string(index=False))
data=a[a.matched_all_slides].copy();assert len(data)==240
rows=[]
for f in ['CPM_log2FC','inside_CPM_log2FC','ex_CPM_log2FC','extra_pct_delta_pp','full_pp']:
 for k in evs:
  l=k+'_log2FC';z=data.dropna(subset=[f,l]);r,p=spearmanr(z[f],z[l]);check=None
  if f!='full_pp':
   v=z.dropna(subset=['shared_'+f]);check=spearmanr(v['shared_'+f],v[l]).statistic
  rows.append([f,k,len(z),r,p,check])
cr=pd.DataFrame(rows,columns=['tissue','cohort','n','rho','P','shared_rho']);cr['BH_q']=false_discovery_control(cr.P)
write(cr,'correlations');print(cr.round(5).to_string(index=False))
for x in [a[a.set127==1],a[a.set9==1],data]:
 v=x[x.EV_complete];t=v[v.EV_all_up==True]
 print('N',len(x),'complete',len(v),'three up',len(t),'distinct sig up',t.loc[t.up_signif_count>0,'gene'].to_list(),'allpass, down-tissue, up-EV',t.loc[(t.pass_full==4)&(t.ex_CPM_log2FC<0),'gene'].to_list())
print(a.loc[a.set9==1,['gene','CPM_log2FC','inside_CPM_log2FC','ex_CPM_log2FC','extra_pct_delta_pp','shared_ex_CPM_log2FC','Dwivedi_FC','Zhao_FC','Zhu_FC']].round(3).to_string(index=False))
for k in evs:
 t=a[(a['set127']==1)&(a[k+'_BH']<.05)]
 print(k,t[['gene',k+'_FC']].round(3).values.tolist())
