from base import *
from scipy import stats
r=P('results')
def verify():
 board=pd.read_parquet(r/'all_leaderboards.parquet')
 for version in ['legacy','grid2','grid25','seed73']:
  df=pd.read_parquet(r/f'by_unit_{version}.parquet')
  assert len(df)==29929 and (df.C+df.O+df.U==df.outside).all()
  assert df[df.level=='package'].total.sum()==391135335 and df[df.level=='package'].outside.sum()==34727174
  assert np.allclose(df.R,np.maximum(0,df.O-df.B)) and (df.R_post==df.R*df.reject).all()
  assert np.allclose(df.one_after_pp,100*(df.R5*df.reject-df.E1)/df.D)
  assert (df.one_upper_pp>=df.one_after_pp-1e-8).all()
  assert np.max(np.abs(df.gate_after_pp-100*(df.gate_obs-df.gate_exp)/df.D))<1e-8
  for study,m in [('Calgary',989),('Edinburgh',960),('Washington',1000),('Hamburg',480),('CosMx9',864),('External5',864),('Calgary17',989)]:
   a=board[(board.branch==version)&(board.cohort==study)&(board.panel=='all')]
   assert len(a)==m and a.gene.nunique()==m
   for col in ['one_before_pp','one_after_pp','gate_after_pp','legacy_layer_pp','raw_pp']:
    assert np.array_equal(stats.rankdata(-a[col],method='min'),a[col+'_rank'])
   dataset=df[df.level=='package']
   if study=='Calgary17':dataset=df[df.level=='sample_group']
   elif study=='CosMx9':dataset=dataset[dataset.study!='Hamburg']
   elif study=='External5':dataset=dataset[dataset.study.isin(['Edinburgh','Washington'])]
   else:dataset=dataset[dataset.study==study]
   ranktab=dataset.pivot(index='gene',columns='unit',values='one_after_pp').dropna().mean(axis=1)
   assert np.allclose(ranktab.loc[a.gene],a.one_after_pp)
 print('PASS: 4 settings, 29929 records per setting (including both Calgary levels), counts, effects and rankings')
 for j in ['CosMx9','Hamburg']:
  t=pd.read_csv('qc/baseline_'+j+'.csv')
  assert (t.rank_recomputed==t.rank_historical).all() and t.abs_error.max()<1e-8
  print(j,len(t),float(t.abs_error.max()))
 t=pd.read_csv('qc/independent_GPX3.csv');assert len(t)==140 and t.ks_error.max()<1e-7
 t=pd.read_csv('qc/single_gene_recovery.csv');assert t.confirmed.all() and len(t)==62
 assert pd.read_csv('qc/gene_folds.csv').fold.ne(pd.read_csv('replicate/qc/gene_folds.csv').fold).mean()>.8
 print('PASS: single-gene validation, Rayleigh estimation, repeat split')
if __name__=='__main__':verify()
