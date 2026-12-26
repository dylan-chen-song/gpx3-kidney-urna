import numpy as np,pandas as pd,statsmodels.formula.api as sm
from scipy.stats import false_discovery_control as bh
import hashlib
from pathlib import Path as P
assert hashlib.sha256(P('results/00_frozen.csv').read_bytes()).hexdigest()==P('results/00_frozen.sha256').read_text().split()[0]
d=pd.read_csv('results/01_panel.csv')
d['logCPM']=np.log10(d.cpm);d['logLen']=np.log2(d.length);d['logUTR']=np.log2(d.utr3+1)
d['noSP']=1-d.signal;d['otherSP']=d.signal-d.strict
outcomes=['other_pct','local_pp','post_pct','bg_pct','other_pp_N','symmetric_pp_N','one_upper_pp_N','gate_after_pp_N','U_pct','pooled_other_pct','pooled_local_pp','one_after_pp']
main=outcomes[:2];res=[];ranks=[];cv=[];summary=[];loo=[]
basic='logCPM+logLen+logUTR'
for study,full in d.groupby('study'):
 a=full.query("status=='complete'").copy();no=a.query("gene!='GPX3'")
 summary.append([study,len(full),len(a),int(a.signal.sum()),int(a.strict.sum()),int(a.selenium.sum()),int(full.total.sum()),int(full.O.sum()),int(full.U.sum())])
 for y in outcomes:
  models=[('base',a,'signal+'+basic),('noGPX3',no,'signal+'+basic),('strict',a,'strict+'+basic),('strict_noGPX3',no,'strict+'+basic)]
  if y in main+['post_pct','other_pp_N','symmetric_pp_N']:
   models+=[('three_groups',a,'strict+otherSP+'+basic),('spline',a,'signal+bs(logCPM,df=4)+logLen+logUTR'),('spline_noGPX3',no,'signal+bs(logCPM,df=4)+logLen+logUTR'),('fold',a,'signal+'+basic+'+C(fold_id)'),('expr_only',full.dropna(subset=['signal']),'signal+logCPM'),('high_N',a[a.cpm>=a.cpm.median()],'signal+'+basic),('strict_spline_noGPX3',no,'strict+bs(logCPM,df=4)+logLen+logUTR')]
  for name,v,rhs in models:
   m=sm.ols(y+'~'+rhs,v.rename(columns={'C':'cell_count','fold':'fold_id'})).fit(cov_type='HC3',use_t=True)
   for k in ['signal','strict','otherSP','logCPM','logLen','logUTR']:
    if k not in m.params:continue
    res.append([study,y,name,k,int(m.nobs),m.params[k],m.bse[k],*m.conf_int().loc[k],m.pvalues[k],m.rsquared,m.rsquared_adj])
   if name=='base' and y in main+['post_pct']:
    hat=m.get_influence().hat_matrix_diag;err=m.resid/(1-hat)
    z=a[['study','gene','signal','strict','total',y]].copy().rename(columns={y:'observed'});z['outcome']=y;z['LOO_error']=err;z['LOO_prediction']=z.observed-err;z['LOO_rank']=z.LOO_error.rank(method='min',ascending=False);z['leverage']=hat;loo.append(z)
    for group,f in [('panel',full),('SP',full.query('signal==1')),('strict',full.query('strict==1'))]:
     zz=z[z.gene.isin(f.gene)];target=zz.query("gene=='GPX3'").iloc[0]
     ranks.append([study,y,group,len(f),int((f[y]>target.observed).sum()+1),target.observed,target.LOO_prediction,target.LOO_error,int((zz.LOO_error>target.LOO_error).sum()+1),len(zz),target.leverage,','.join(f.nlargest(5,y).gene)])
    for tag,dat in [('all',a),('noGPX3',no)]:
     for ablate in ['none','signal','logCPM','logLen','logUTR']:
      cols=[k for k in ['signal','logCPM','logLen','logUTR'] if k!=ablate]
      X=np.c_[np.ones(len(dat)),dat[cols].values];Y=dat[y].values;pred=np.empty_like(Y)
      for k in range(10):
       take=dat.fold.values==k;pred[take]=X[take]@np.linalg.lstsq(X[~take],Y[~take],rcond=None)[0]
      cv.append([study,y,tag,ablate,1-np.sum((Y-pred)**2)/np.sum((Y-Y.mean())**2)])
r=pd.DataFrame(res,columns='study outcome model term n coef se lo hi p r2 adj_r2'.split())
for key in ['signal','strict']:
 m=(r.term==key)&(r.model==('base' if key=='signal' else 'strict'))&r.outcome.isin(main)
 assert m.sum()==8;r.loc[m,'q8']=bh(r.loc[m,'p'].values)
m=r.model.eq('base')&r.outcome.isin(main);r.loc[m,'q32']=bh(r.loc[m,'p'].values)
r.to_csv('results/01_models.csv',index=False);r[m].to_csv('results/01_primary.csv',index=False)
pd.concat(loo).to_csv('results/01_LOO.csv',index=False)
pd.DataFrame(summary,columns='study panel complete SP strict selenium N O U'.split()).to_csv('results/01_coverage.csv',index=False)
rank=pd.DataFrame(ranks,columns='study outcome class n rank observed expected_loo residual_loo residual_rank n_loo leverage top5'.split());rank.to_csv('results/01_GPX3_ranks.csv',index=False)
c=pd.DataFrame(cv,columns='study outcome subset omitted cv_r2'.split());c['increment']=c.groupby(['study','outcome','subset']).cv_r2.transform('first')-c.cv_r2;c.to_csv('results/01_crossvalidation.csv',index=False)
print(r.loc[r.model.isin(['base','strict','noGPX3'])&r.outcome.isin(main)&r.term.isin(['signal','strict']),['study','outcome','model','coef','lo','hi','p','q8']].round(5).to_string(index=False))
print(rank.query("outcome in ['other_pct','local_pp'] and `class`=='strict'").round(3).to_string(index=False))
