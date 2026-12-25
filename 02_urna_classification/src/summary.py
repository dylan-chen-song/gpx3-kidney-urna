from base import *
import glob
def read(n):return pd.read_csv('results/'+n+'.csv',dtype={'slide':str,'unit':str},keep_default_na=False)
r=read('R4_by_unit');u=read('R5_by_unit');se=read('R5_sensitivity')
def describe(x,s,cols,w):
 out={}
 for k in cols:
  y=x[k].to_numpy(float);b=(w@y) if w is not None else None
  out[k]=y.mean();out[k+'_unit_min']=y.min();out[k+'_unit_max']=y.max()
  if b is not None:out[k+'_lo'],out[k+'_hi']=np.percentile(b,[2.5,97.5])
  if k.startswith('delta'):
   for label,mask in [('pos',y>0),('neg',y<0),('zero',y==0),('na',~np.isfinite(y))]:out[k+'_'+label]=mask.sum()
 return out
cols=['p_C','p_O','p_U','p_bg','p_R','p_Rmax','evaluable','C_valid','B','B_max']
metrics=['coverage','original_coverage','delta0','delta1','deltaC','deltaU','delta2_one','delta2_sym','one_minus_raw','sym_minus_raw','one_minus_O','sym_minus_O','delta2_one_max','delta2_one_mean','delta2_sym_max','delta2_sym_mean','deducted_fraction','depleted','B5','E1','E2','2_one_obs_pct','2_one_exp_pct','2_sym_exp_pct','U_obs_pct','U_exp_pct']
out=[];o=[];z=[];boot=[]
for study,x in r.groupby('study',sort=False):
 w=None;method='descriptive'
 if study in ['Calgary','Hamburg']:
  run=study=='Hamburg';ids,lab=pd.factorize(x.run if run else x.unit);n=len(lab)
  assert n==(5 if run else 17)
  draw=np.random.default_rng(0 if run else 12).integers(n,size=(10000,n))
  ww=(draw[:,:,None]==ids[None,None,:]).sum(axis=1);w=ww/ww.sum(axis=1,keepdims=True)
  save(root/(study+'_bootstrap.npz'),draws=draw,labels=np.array(lab,dtype=str),weights=w,units=np.array(x.unit,dtype=str))
  method='run bootstrap' if run else 'sample group bootstrap'
 h=dict(study=study,units=len(x),N=x.N.sum(),resampling=method,**describe(x,study,cols,w))
 for name in ['C','O','U','M_bg','R']:
  h[name+'_sum']=x[name].sum();h[name+'_pooled']=x[name].sum()/h['N']
 h['p_Rmax_pooled']=(x.p_Rmax*x.N).sum()/h['N']
 out.append(h)
 for cond in ['all','outside']:
  def sub(y):return y[(y.study==study)&(y.denominator==cond)].set_index('unit').loc[x.unit]
  a=sub(u)
  q=dict(study=study,denominator=cond,units=len(a),total=a.total.sum(),D=a.D.sum(),coverage_pooled=a.D.sum()/a.total.sum(),resampling=method)
  o.append({**q,**describe(a,study,metrics,w)})
  if w is not None:
   boot.append(pd.DataFrame(w@a[metrics].values,columns=metrics).assign(study=study,denominator=cond,draw_id=np.arange(10000)))
  for (scale,setting),v in se.groupby(['scale','setting']):
   vs=sub(v);z.append({**q,**describe(vs,study,metrics,w),'scale':scale,'setting':setting,'total':vs.total.sum(),'D':vs.D.sum(),'coverage_pooled':vs.D.sum()/vs.total.sum()})
pd.DataFrame(out).to_csv('results/study_summary.csv',index=False)
oo=pd.DataFrame(o);oo.to_csv('results/R5_by_study.csv',index=False)
pd.DataFrame(z).to_csv('results/R5_sensitivity_study.csv',index=False)
pd.concat(boot).to_parquet('results/paired_bootstrap.parquet',index=False,compression='zstd')
print(oo[['study','denominator','coverage','delta0','delta1','delta2_one','delta2_one_pos','delta2_one_lo','delta2_one_hi','delta2_sym','delta2_sym_pos','delta2_sym_lo','delta2_sym_hi']].round(5).to_string(index=False))
if P('results/sensitivity.csv').exists():
 sen=read('sensitivity')
 key=sen[(sen.weight=='grid')&(sen.config!='legacy_tx')]
 assert len(key)==31*24
 p=key.groupby(['study','config','k','sigma','cut','q'],sort=False)[cols+['Jaccard','C_to_O','O_to_C']].mean().reset_index()
 p.to_csv('results/sensitivity_study.csv',index=False);p.groupby('study')[cols+['Jaccard']].agg(['min','max']).to_csv('results/sensitivity_ranges.csv')
 print(p.groupby('study')[['p_R','Jaccard']].agg(['min','max']))
 pd.concat([pd.read_csv(v) for v in sorted(glob.glob('qc/ref_*.csv'))]).to_csv('qc/references.csv',index=False)
