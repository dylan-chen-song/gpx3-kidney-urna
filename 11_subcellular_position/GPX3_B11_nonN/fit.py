from pathlib import Path
import pandas as pd,numpy as np
import statsmodels.api as sm
from scipy.stats import t as tdist
from engine import run
out=Path('out');out.mkdir(exist_ok=True)
b=pd.read_csv('inputs/b11.csv').set_index('gene')
assert len(b)==633 and b.index.is_unique and b.n_assigned.min()>=500
p=pd.read_csv('inputs/packages.csv').query("version=='corrected'").rename(columns={'target':'gene'})
raw=pd.read_csv('inputs/compartments.csv')
assert (raw.raw_unknown==0).all()
def loc(d):
 d=d.copy().reset_index(drop=True)
 for key in ['raw','PT','linked']:
  x=(d[key+'_cyto']+d[key+'_mem']).to_numpy()
  y=d[key+'_nuc'].to_numpy()
  d[key+'_pct']=100*x/(x+y)
  d[key+'_cyto_pct']=100*d[key+'_cyto']/(d[key+'_cyto']+y)
  if key!='linked':
   q=run(x,y,list(d.gene))
   assert np.array_equal(d.gene.to_numpy(),q.gene.to_numpy())
   d[key+'_log2FC']=q.log2fc.to_numpy()
 return d
d=pd.concat([loc(a) for _,a in raw.groupby('pkg',sort=False)])
d=d[d.gene.isin(b.index)].merge(p[['gene','pkg','total_n','excess_pp','outside_n','lab']],on=['gene','pkg'],validate='1:1')
assert len(d)==9*len(b) and d.groupby('gene').size().eq(9).all()
assert np.array_equal((d.raw_cyto+d.raw_nuc+d.raw_mem+d.raw_unassigned)*(1+d.code.eq('W1').astype(int)),d.total_n)
assert np.allclose(d.groupby('gene').excess_pp.mean().loc[b.index],b.mean_excess,atol=1e-10,rtol=0)
assert np.array_equal(d.groupby('gene').total_n.median().loc[b.index],b.median_total)
d.to_csv(out/'package_values.csv',index=False)
cov=['raw_pct','raw_cyto_pct','raw_log2FC','PT_pct','PT_log2FC','linked_pct']
b=b.join(d.groupby('gene')[cov].mean())
assert np.isfinite(b.to_numpy()).all()
b['log_length']=np.log10(b.tx_len);b['log_abundance']=np.log10(b.median_total)
b['curve']=((b.raw_pct-b.raw_pct.mean())/10)**2
base=['log_length','log_abundance','pt_share']
def fit(data,cols,tag,details=False):
 X=sm.add_constant(data[cols],has_constant='add')
 y=data.mean_excess
 i=data.index.get_loc('GPX3')
 m=sm.OLS(y,X).fit();inf=m.get_influence()
 pred=m.fittedvalues;r=m.resid
 h=inf.hat_matrix_diag
 loo=r/(1-h)
 other=data.index!='GPX3'
 ref=sm.OLS(y[other],X[other]).fit()
 gp=X.loc[['GPX3']]
 predloo=ref.get_prediction(gp).summary_frame().iloc[0]
 assert np.isclose(y.iloc[i]-predloo['mean'],loo.iloc[i])
 V=X.loc['GPX3'].to_numpy()
 se=ref.get_robustcov_results(cov_type='HC3')
 ci=se.conf_int()[-1]
 # LOO error among non-GPX3 genes, with GPX3 excluded throughout.
 err=ref.resid/(1-ref.get_influence().hat_matrix_diag)
 rec=dict(model=tag,n=len(data),obs=y.iloc[i],fit=pred.iloc[i],resid=r.iloc[i],rank=int(r.rank(ascending=False).iloc[i]),leftout_fit=predloo['mean'],leftout_resid=loo.iloc[i],leftout_rank=int(loo.rank(ascending=False).iloc[i]),loo_pi_lo=predloo.obs_ci_lower,loo_pi_hi=predloo.obs_ci_upper,R2=m.rsquared,R2_noGP=ref.rsquared,loo_rmse_noGP=np.sqrt((err**2).mean()),loo_mae_noGP=abs(err).mean(),leverage=h[i],leverage_rank=int(1+sum(h>h[i])),cooksD=inf.cooks_distance[0][i],beta_last_noGP=ref.params.iloc[-1],hc3_lo=ci[0],hc3_hi=ci[1],hc3_p=se.pvalues[-1])
 if details:
  for field,v in [('fit',pred),('resid',r),('lev',h),('loo_resid',loo),('loo_pred',y-loo),('resid_rank',r.rank(ascending=False))]:data[tag+'_'+field]=v
  co=pd.DataFrame({'term':X.columns,'full':m.params.to_numpy(),'without_GPX3':ref.params.to_numpy(),'HC3_SE_noGP':se.bse,'HC3_p_noGP':se.pvalues,'HC3_lo_noGP':se.conf_int()[:,0],'HC3_hi_noGP':se.conf_int()[:,1]})
  co.to_csv(out/(tag+'_coefficients.csv'),index=False)
 return rec
res=[fit(b,base,'B11',True),fit(b,base+['raw_pct'],'B11_nonN',True)]
assert np.allclose(b.B11_resid,b.resid2,rtol=0,atol=1e-9) and np.allclose(b.B11_fit,b.fitted2,rtol=0,atol=1e-9)
for k in cov[1:]:
 res.append(fit(b,base+[k],k))
res.append(fit(b,base+['raw_pct','curve'],'quadratic'))
result=pd.DataFrame(res);result.to_csv(out/'models.csv',index=False)
print(result[['model','obs','fit','resid','rank','leftout_fit','leftout_resid','leftout_rank','R2','loo_rmse_noGP','leverage']].round(5).to_string(index=False))
print(result.iloc[1].round(6).to_dict())
print(b.nlargest(7,'raw_pct')[['raw_pct','pt_share','median_total','mean_excess','B11_nonN_resid']].round(4))
ref=b.drop('GPX3')
gp=b.loc['GPX3']
b['abundance_ratio_to_gp']=b.median_total/gp.median_total
b['pt_gap_pp']=100*(b.pt_share-gp.pt_share)
b['nonN_gap_pp']=b.raw_pct-gp.raw_pct
b['comparable_abundance']=b.abundance_ratio_to_gp.between(.5,2)
b['comparable_pt']=b.pt_gap_pp.abs()<=10
b['comparable_location']=b.nonN_gap_pp.abs()<=5
b.sort_values('B11_nonN_resid',ascending=False).to_csv(out/'genes_633.csv')
print('nearest',b.drop('GPX3').query("comparable_abundance and comparable_pt").nlargest(5,'raw_pct')[['median_total','pt_share','raw_pct']])
for q in [base,base+['raw_pct']]:
 X=sm.add_constant(b[q])
 m=sm.RLM(b.mean_excess,X,M=sm.robust.norms.HuberT(t=1.35)).fit(maxiter=500)
 m2=sm.RLM(ref.mean_excess,X.loc[ref.index],M=sm.robust.norms.HuberT(t=1.35)).fit(maxiter=500)
 print('Huber',q,m.resid.loc['GPX3'],gp.mean_excess-X.loc['GPX3']@m2.params)
 result.loc[len(result)]=dict(model='Huber_'+q[-1],n=len(b),obs=gp.mean_excess,fit=gp.mean_excess-m.resid.loc['GPX3'],resid=m.resid.loc['GPX3'],rank=m.resid.rank(ascending=False).loc['GPX3'],leftout_fit=X.loc['GPX3']@m2.params,leftout_resid=gp.mean_excess-X.loc['GPX3']@m2.params)
result.to_csv(out/'models.csv',index=False)
# Refit the same 633 genes, retaining B11 PT-share and length. Average response and non-nuclear percentage and recompute median abundance on included packages.
rows=[]
for lab,part in [('omit_'+q,d[d.lab!=q]) for q in d.lab.unique()]+[('alone_'+q,d[d.lab==q]) for q in d.lab.unique()]+[('omit_'+q,d[d.code!=q]) for q in d.code.unique()]:
 t=b.copy()
 ag=part.groupby('gene')
 t['mean_excess']=ag.excess_pp.mean();t['log_abundance']=np.log10(ag.total_n.median());t['raw_pct']=ag.raw_pct.mean()
 for key,cols in [('base',base),('nonN',base+['raw_pct'])]:
  row=fit(t,cols,key)
  rows.append(dict(set=lab,packages=part.pkg.nunique(),GP_pct=t.loc['GPX3','raw_pct'],max_other=t.drop('GPX3').raw_pct.max(),**row))
u=pd.DataFrame(rows)
u.to_csv(out/'package_sensitivity.csv',index=False)
print(u.query("model=='nonN'").iloc[:6][['set','obs','GP_pct','max_other','resid','rank','leftout_resid']].round(4))
