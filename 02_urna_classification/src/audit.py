"""Delivery-level numerical tests supplementing the independent point/block checks."""
import numpy as np,pandas as pd,pyarrow.parquet as pq
from pathlib import Path
def read(n):return pd.read_csv(n+'.csv',dtype={'unit':str,'slide':str})
def audit():
 a=read('qc/input_counts');assert len(a)==18 and a.matched.all() and not a.probe_errors.sum()
 assert a.GPX3.sum()==10300407 and a.N.sum()==1251856 and a.other.sum()==380834928
 f=read('qc/R5_folds');assert len(f)==930 and not (f.duplicate+f.unwritten).sum() and (f.scored_once==f.external).all()
 h=read('qc/R1_reproduction').set_index('pkg')
 q=read('qc/R1_Calgary_groups').groupby('pkg')[['gp','ext','valid','observed','expected']].sum()
 np.testing.assert_allclose(q,h.loc[q.index,q.columns],atol=1e-6,rtol=0)
 assert h.pass_R1.all() and h.error_local_pp.abs().max()<1e-8
 r=read('results/R4_by_unit');s=read('results/sensitivity');u=read('results/R5_by_unit');v=read('results/R5_sensitivity')
 assert len(r)==31 and len(s)==31*27 and len(u)==62 and len(v)==62*7
 assert (s.N==s.unit.map(r.set_index('unit').N)).all()
 assert len(read('results/control_by_probe'))==589 and len(read('results/control_sensitivity'))==589*27
 for t in (r,s):
  assert np.all(t.N==t.C+t.O+t.U) and np.allclose(t.N,t.C+t.M_bg+t.R+t.U)
 for t in (u,v):
  assert ((t.E2>=0)&(t.E2<=t.E1+1e-6)).all()
  assert np.allclose(t.delta0,t.deltaC+t.delta1+t.deltaU,atol=1e-8)
  for suffix in ['','_mean','_max']:assert (t['delta2_one'+suffix]<=t['delta2_sym'+suffix]+1e-8).all()
 for name,df,cols in [('study_summary',r,['p_C','p_O','p_U','p_R','p_bg','p_Rmax']),('R5_by_study',u,['coverage','delta0','delta1','delta2_one','delta2_sym'])]:
  keys=['study']+(['denominator'] if 'denominator' in df else [])
  np.testing.assert_allclose(df.groupby(keys)[cols].mean(),read('results/'+name).set_index(keys)[cols].sort_index(),atol=1e-10)
 for file in ['qc/Sainsc_validation','qc/Sainsc_H1_middle']:
  g=read(file);assert not (g.total_mismatch+g.background_mismatch).sum() and g.max_delta.max()<2e-5
 assert read('qc/floor_precision')[['x_mismatch','y_mismatch']].sum().sum()==0
 for n in [3,4,5]:
  for ext in ['svg','png']:assert Path(f'figures/Figure{n}.{ext}').stat().st_size>10000
 print('PASS: inputs, Calgary regrouping, 930 fold/class checks, calibration, 27 full-map configurations, 7 paired R5 settings, both denominators, study means and plots.')
if __name__=='__main__':audit()
