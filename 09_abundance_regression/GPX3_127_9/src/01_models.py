import numpy as np,pandas as pd, hashlib
import statsmodels.formula.api as sm
from scipy.stats import fisher_exact,false_discovery_control as bh,mannwhitneyu
from scipy.stats.contingency import odds_ratio
from pathlib import Path as P
from firth import fit
assert hashlib.sha256(P('results/00_frozen.csv').read_bytes()).hexdigest()==P('results/00_frozen.sha256').read_text().split()[0]
d=pd.read_csv('results/01_panel.csv');d['logCPM']=np.log10(d.cpm)
d['zCPM']=d.groupby('study').logCPM.transform(lambda x:(x-x.mean())/x.std(ddof=0))
d['logLen']=np.log2(d.length);d['logUTR']=np.log2(1+d.utr3)
studies=['Calgary','Edinburgh','Hamburg','Washington']
g=d.groupby('gene');a=g[['n_studies','n_positive','set127','set9','symbol','HGNC','ensembl','uniprot','signal','strict','secreted','TM','selenium','source','transcript','length','utr3','logLen','logUTR','status']].first()
a['zCPM']=g.zCPM.mean();a['min_zCPM']=g.zCPM.min();a['four']=(a.n_studies==4).astype(int)
a['panel']=g.study.apply(lambda z:''.join(sorted(x[0] for x in z)))
for st in studies:
 t=d[d.study==st].set_index('gene')
 for col in ['total','O','other_pct','retained_pct','full_pp','full_pp_rank','pass_full','units']:
  a[st+'_'+col]=t[col]
a['mean_rank_fraction']=d.assign(frac=d.full_pp_rank/d.groupby('study').gene.transform('size')).groupby('gene').frac.mean()
a=a.sort_values(['n_positive','mean_rank_fraction'],ascending=[False,True]).reset_index()
a.to_csv('results/01_all_genes.csv',index=False)
for group in ['set127','set9']:a[a[group]==1].to_csv('results/'+group+'.csv',index=False)
strata=[('127','set127',a[a.n_studies>=3]),('9','set9',a[a.n_studies==4]),('127_three','set127',a[a.n_studies==3]),('127_four','set127',a[a.n_studies==4]),('127_CEW','set127',a[a.panel=='CEW']),('127_without9','set127',a[(a.n_studies>=3)&(a.set9==0)]),('9_vs34','set9',a[(a.n_studies==4)&(a.set127==1)])]
def exact(f,y,x):
 b=f.dropna(subset=[x]);pos=b[y]==1;t=b[x]==1
 ct=np.array([[(pos&t).sum(),(pos&~t).sum()],[(~pos&t).sum(),(~pos&~t).sum()]])
 OR,p=fisher_exact(ct);ci=odds_ratio(ct).confidence_interval()
 return dict(hit=int(ct[0,0]),cases=int(pos.sum()),other_hit=int(ct[1,0]),controls=int((~pos).sum()),OR=OR,lo=ci.low,hi=ci.high,p=p)
e=[];models=[];desc=[]
for tag,y,b in strata:
 for rm in [0,1]:
  v=b[b.gene!='GPX3'] if rm else b
  for x in ['signal','strict']:
   e.append(dict(group=tag,omit_GPX3=rm,term=x,**exact(v,y,x)))
   if tag=='9_vs34':continue
   terms=[x,'zCPM','logLen','logUTR']+(['four'] if v.four.nunique()>1 else [])
   for row in fit(v,y,terms,None if tag in ['127','9'] and not rm else [x]):
    models.append(dict(group=tag,omit_GPX3=rm,definition=x,**row))
  if not rm:
   for x in ['zCPM','length','utr3']:
    inside=v[v[y]==1][x].dropna();other=v[v[y]==0][x].dropna()
    desc.append([tag,x,len(inside),len(other),inside.median(),other.median(),mannwhitneyu(inside,other).pvalue])
pd.DataFrame(desc,columns='group attribute n_in n_rest median_in median_rest p'.split()).to_csv('results/01_continuous.csv',index=False)
for records,file in [(e,'01_fisher'),(models,'01_firth')]:
 f=pd.DataFrame(records);main=f.group.isin(['127','9'])&f.omit_GPX3.eq(0)&f.term.isin(['signal','strict'])
 assert main.sum()==4;f.loc[main,'q4']=bh(f.loc[main,'p']);f.to_csv('results/'+file+'.csv',index=False)
 print(file);print(f[main].round(5).to_string(index=False))
slopes=[];ranks=[];pred=[]
for st,z in d.groupby('study'):
 for outcome in ['other_pct','retained_pct','full_pp']:
  for attr in ['signal','strict']:
   for tag,v in [('all',z),('noGPX3',z[z.gene!='GPX3']),('spline',z),('common',z[z.n_studies==4]),('minimal',z)]:
    rhs=attr+'+'+('bs(logCPM,df=4)' if tag=='spline' else 'logCPM')+('' if tag=='minimal' else '+logLen+logUTR')
    m=sm.ols(outcome+'~'+rhs,v).fit(cov_type='HC3',use_t=True)
    for x in m.params.index:
     if x in ['signal','strict','logCPM','logLen','logUTR']:
      slopes.append(dict(study=st,outcome=outcome,definition=attr,model=tag,term=x,n=int(m.nobs),coef=m.params[x],lo=m.conf_int().loc[x,0],hi=m.conf_int().loc[x,1],p=m.pvalues[x],r2=m.rsquared))
    if tag=='all' and attr=='signal':
     used=v.loc[m.model.data.row_labels].copy();resid=m.resid/(1-m.get_influence().hat_matrix_diag)
     used['loo_error']=resid;used['loo_prediction']=used[outcome]-resid;used['loo_rank']=resid.rank(ascending=False,method='min');used['outcome']=outcome;used['observed']=used[outcome]
     pred.append(used[['study','gene','outcome','observed','loo_prediction','loo_error','loo_rank']])
  for group,subset in [('panel',z),('strict',z[z.strict==1]),('signal',z[z.signal==1]),('127',z[z.set127==1]),('9',z[z.set9==1])]:
   for _,r in subset[subset.set9==1].iterrows():
    ranks.append([st,outcome,group,r.gene,r[outcome],1+(subset[outcome]>r[outcome]).sum(),len(subset)])
u=pd.DataFrame(slopes);core=u.model.eq('all')&u.term.eq(u.definition);u.loc[core,'q24']=bh(u.loc[core,'p'])
aux=u.model.eq('all')&u.definition.eq('signal')&~u.term.eq('signal');u.loc[aux,'q36']=bh(u.loc[aux,'p'])
u.to_csv('results/01_study_regression.csv',index=False)
pd.concat(pred).to_csv('results/01_leave_one_out.csv',index=False)
pd.DataFrame(ranks,columns='study outcome group gene value rank denominator'.split()).to_csv('results/01_nine_ranks.csv',index=False)
print(u[core&u.outcome.eq('full_pp')][['study','term','coef','lo','hi','p','q24']].round(5).to_string(index=False))
