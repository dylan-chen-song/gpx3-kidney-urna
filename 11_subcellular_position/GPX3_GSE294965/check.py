import pandas as pd,numpy as np
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests
from pathlib import Path
r=Path('ref')
def read(p):return pd.read_csv(r/p,dtype={'slide':str,'slide_id':str})
e=read('experiment_metadata.csv')
m=e.set_index('slide_id').experiment_uuid
d=read('feature_filter_membership_ddof0.csv')
d=d[d.feature_type=='Gene Expression'].copy()
f=pd.concat([read(p.name) for p in sorted(r.glob('GSM*gene_effects.csv'))])
f=f[f.background_version=='biological_only'].rename(columns={'target':'name'})
a=d.merge(f[['gsm','name','total_n','outside_n','expected_n','excess_pp','effective_blocks']],on=['gsm','name'],how='left',validate='1:1')
a['run']=a.slide.map(m)
assert a.run.nunique()==5 and a.run.notna().all()
a['obs_pct']=100*a.outside_n/a.total_n
a['exp_pct']=100*a.expected_n/a.total_n
assert np.allclose(a.obs_pct-a.exp_pct,a.excess_pp,equal_nan=True)
a['difference_pp']=a.obs_pct-a.exp_pct
a['naive_other_pct']=100*(a.groupby('slide').qv20_outside_n.transform('sum')-a.qv20_outside_n)/(a.groupby('slide').qv20_total_n.transform('sum')-a.qv20_total_n)
a.to_csv('results/gene_slides.csv',index=False)
g=a[a.name=='GPX3'].copy()
g.to_csv('results/GPX3_slides.csv',index=False)
print(g[['slide','qv20_total_n','qv20_outside_n','obs_pct','exp_pct','excess_pp']].to_string(index=False))
print(g[['qv20_total_n','qv20_outside_n','total_n','outside_n','expected_n']].sum())
z=[]
for label,b in [('all9',a),('linked8',a[a.slide!='0011186'])]:
 k=b.groupby('name').retained_biological.all()
 b=b[b.name.isin(k[k].index)]
 x=b.pivot(index='slide',columns='name',values='excess_pp')
 assert x.notna().all().all()
 if label=='all9':
  old=read('ranking_biological_background_ddof0.csv').set_index('target')
  assert set(x.columns)==set(old.index) and np.allclose(x.mean(),old.loc[x.columns].mean_excess_pp)
 y=x.groupby(m).mean()
 t=pd.DataFrame({'mean_pp':x.mean(),'min_pp':x.min(),'max_pp':x.max(),'positive_slides':(x>0).sum(),'positive_runs':(y>0).sum(),'run_mean_pp':y.mean(),'run_min_pp':y.min(),'run_max_pp':y.max(),'rank':x.mean().rank(ascending=False),'run_loo_min':((y.sum()-y)/(len(y)-1)).min(),'run_loo_max':((y.sum()-y)/(len(y)-1)).max()})
 t['run_sign_p']=[binomtest(int(i),len(y)).pvalue for i in t.positive_runs]
 t['run_sign_q']=multipletests(t.run_sign_p,method='fdr_bh')[1]
 t['scope']=label
 z.append(t)
 print(label,len(t),t.loc['GPX3'].to_dict())
 y.T.to_csv('results/run_'+label+'.csv')
pd.concat(z).to_csv('results/genes.csv')
p=read('patient_effects_all_background_radius_variants.csv')
p=p[p.background_version=='biological_only']
print(p.groupby('radius_um').excess_pp.agg(['size','mean','median',lambda v:(v>0).sum()]))
print(p.groupby('radius_um').GPX3_out.sum())
c=read('slide_allocation_coverage_all_radii.csv')
cov=c[c.has_author_patient_labels].groupby('radius_um')[['allocated_GPX3_outside','GPX3_outside']].sum()
cov['allocated_pct']=100*cov.allocated_GPX3_outside/cov.GPX3_outside
cov=cov.join(p.groupby('radius_um').agg(patient_labels=('patient','nunique'),positive=('excess_pp',lambda v:(v>0).sum()),effective_out=('GPX3_out','sum'),mean_pp=('excess_pp','mean'),median_pp=('excess_pp','median')))
cov.to_csv('results/patient_radius.csv')
print(cov.to_string())
