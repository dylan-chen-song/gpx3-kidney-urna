from pathlib import Path
import pandas as pd, numpy as np, statsmodels.formula.api as sm
import os
root=Path(os.getenv('PROJECT','data/Project'))/'GPX3_127_9'
d=pd.read_parquet(root/'inputs/by_unit_legacy.parquet').query("level=='package'").copy()
assert len(d)==13116 and not d.duplicated(['pkg','gene']).any()
d['scorable_pp']=100*(d.Y_matched-d.E0-d.U_matched+d.EU)/d.total
d['other_excess']=100*(d.O_matched-d.E1)/d.total
d['final_excess']=d.legacy_layer_pp*d.D/d.total
d['before']=100*(d.C+d.O)/d.total
d['after']=100*d.O/d.total
d['gate']=d.total.gt(d.B_total)
d['p99']=d.after*d.gate
d['final']=d.p99*d.p.lt(.05)
d['removed']=d.after-d.final
d['failsP99']=d.after-d.p99
d['failsKS']=d.p99-d.final
d['notest']=d.p99*(d.fit_status!='tested')
d['kept']=d.gate & d.p.lt(.05)
cols=['scorable_pp','other_excess','final_excess','before','after','p99','final','removed','failsP99','failsKS','notest']
z=d.groupby(['study','gene'])[cols].mean().reset_index()
a=pd.read_csv(root/'results/01_panel.csv').merge(z,on=['study','gene'],validate='one_to_one')
for x,y in [('other_pct','after'),('retained_pct','final'),('full_pp','final_excess')]: assert np.allclose(a[x],a[y])
a['logCPM']=np.log10(a.cpm);a['logLen']=np.log2(a.length);a['logUTR']=np.log2(1+a.utr3)
for st,t in a.groupby('study'):
 print(st)
 for v in cols:
  m=sm.ols(v+'~logCPM+signal+logLen+logUTR',t).fit(cov_type='HC3',use_t=True)
  print('%s %.4f (%.4f,%.4f)'%(v,m.params['logCPM'],*m.conf_int().loc['logCPM']))
print(d.query("gene=='GPX3'").groupby('study')[['O','kept','after','final']].agg({'O':'sum','kept':['sum','size'],'after':'mean','final':'mean'}))
