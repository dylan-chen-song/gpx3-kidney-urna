from pathlib import Path
import pandas as pd, numpy as np
from scipy.stats import wilcoxon
from itertools import product
out=Path(__file__).resolve().parent
root=out.parent
d=pd.read_csv(root/'GPX3_PT_panel/results/all_gene_patient_pairs.csv')
s=pd.read_csv(root/'GPX3_PT_BH960/results/joint_960.csv')
ref=pd.read_csv(root/'GPX3_PT_radial/results/pooled_arms.csv').query('method=="primary"')
idx=['study','pkg','sample']
for arm,name in [('low','ref'),('high','inj')]:
 r=ref[ref.arm==arm].set_index(idx).sort_index()
 group=d.groupby(idx)
 assert (group[name+'_centers'].nunique()==1).all()
 assert (group[name+'_centers'].first()==r.n).all()
 assert (group[name+'_total'].sum()==r.bio).all()
 assert (group[name+'_extra'].sum()==r.bg_pass+r.extra).all()
 assert (d[d.gene=='GPX3'].set_index(idx).sort_index()[name+'_total']==r.total).all()
 assert np.allclose(r.area,r.n*np.pi*50**2)
assert len(s)==960 and not d.duplicated(idx+['gene']).any()
up=s[s.all_pass & s.Calgary_sig_up & s.Edinburgh_sig_up].gene.tolist()
down=s[s.all_pass & s.both_down].gene.tolist()
a=[];res=[]
for k,x in [('all_panel',d),('common_960',d[d.gene.isin(s.gene)]),('allpass_203',d[d.gene.isin(s[s.all_pass].gene)]),('down_92',d[d.gene.isin(down)]),*[(g,d[d.gene==g]) for g in ['GPX3']+up]]:
 group=x.groupby(idx)
 t=pd.DataFrame(index=group.size().index)
 t['gene_set']=k;t['n_genes']=group.size()
 for arm in ['ref','inj']:
  t[arm+'_centers']=group[arm+'_centers'].first()
  for v in ['total','extra']:
   t[arm+'_'+v+'_per_center']=group[arm+'_'+v].sum()/t[arm+'_centers']
  t[arm+'_extra_pct']=100*t[arm+'_extra_per_center']/t[arm+'_total_per_center']
 for v in ['total','extra']:
  t[v+'_change_pct']=100*(t['inj_'+v+'_per_center']/t['ref_'+v+'_per_center']-1)
 a.append(t.reset_index())
 for study,u in t.groupby(level=0):
  row=dict(study=study,gene_set=k,patients=len(u))
  for v in ['total','extra']:
   l=u['ref_'+v+'_per_center'];h=u['inj_'+v+'_per_center']
   row.update({v+'_ref_med':l.median(),v+'_inj_med':h.median(),v+'_median_paired_change_pct':u[v+'_change_pct'].median(),v+'_up':sum(h>l),v+'_down':sum(h<l)})
  if k=='common_960':
   delta=u.inj_total_per_center-u.ref_total_per_center
   assert delta.abs().is_unique and not delta.eq(0).any()
   row['total_p_exact']=wilcoxon(delta,method='exact').pvalue
  res.append(row)
r=pd.DataFrame(res);p=r.total_p_exact.dropna().sort_values()
r.loc[p.index,'total_p_Holm_two_cohorts']=(p*[2,1]).cummax().clip(upper=1)
pd.concat(a).to_csv(out/'paired.csv',index=False,encoding='utf-8-sig')
r.to_csv(out/'summary.csv',index=False,encoding='utf-8-sig')
print(r.round(6).to_string(index=False))
a=d[d.gene.isin(down)].copy()
b=(a.inj_total/a.inj_centers-a.ref_total/a.ref_centers).groupby([a.gene,a.study]).median().unstack()
print(pd.crosstab(b.Calgary<0,b.Edinburgh<0))
b.columns=['Calgary_median_change_per_center','Edinburgh_median_change_per_center']
b['both_negative']=b.lt(0).all(axis=1)
b.to_csv(out/'down92_total_deltas.csv',encoding='utf-8-sig')
print(b[b.min(axis=1,numeric_only=True)<0].to_string())
