from train import *
r=P('results');old={k:pd.read_csv(f'inputs/ranking_{t}.csv').set_index('target') for k,t in [('CosMx9','corrected_exact_controls_ddof0'),('Hamburg','biological_background_ddof1')]}
common=set(pd.read_csv('inputs/shared67.csv').gene)
cols=['pass_fraction','pass_by_outside','historical_pp','raw_pp','other_pp','one_before_pp','one_after_pp','one_upper_pp','gate_before_pp','gate_after_pp','legacy_layer_pp','fdr_pp','symmetric_pp','cond_one_before_pp','cond_one_after_pp','cond_gate_after_pp','R_post_fraction','post_by_outside','outside_fraction','other_fraction','R_fraction','residual_by_outside','samefold_one_after_pp','samefold_gate_after_pp','raw_OE','one_OE','gate_OE']
def read(branch):
 root0=P('replicate') if branch=='seed73' else P('.');suffix='legacy' if branch=='seed73' else branch
 a=pd.concat([pd.read_parquet(root0/'intermediate'/p/f'metrics_{suffix}.parquet') for p in pkgs],ignore_index=True)
 a['branch']=branch
 a['historical_pp']=np.where(a.study=='Hamburg',a.raw_pp,100*(a.outside/a.total-a.E0/a.D))
 a['other_fraction']=a.O/a.total
 a['pass_fraction']=a.other_fraction*(a.category=='rejected')
 a['pass_by_outside']=a.O/a.outside*(a.category=='rejected')
 assert np.array_equal(a.C+a.O+a.U,a.outside) and (a.D>0).all() and a[['gene','unit']].duplicated().sum()==0
 assert not len(a[~a.fit_status.isin(['tested','insufficient'])])
 for col in cols:
  if col in a:a[col+'_rank']=a.groupby('unit')[col].rank(method='min',ascending=False)
 return a
def groups_for(a):
 z=a[a.level=='package']
 for s in ['Calgary','Edinburgh','Washington','Hamburg']:yield s,z[z.study==s]
 yield 'CosMx9',z[z.study!='Hamburg']
 yield 'External5',z[z.study.isin(['Edinburgh','Washington'])]
 yield 'Calgary17',a[a.level=='sample_group']
def ranks(a,key,branch):
 metrics=[k for k in cols if k in a]
 h=a.groupby('gene');ngroup=a.unit.nunique()
 t=h[metrics].mean().where(h[metrics].count()==ngroup).loc[h.size()==ngroup].copy()
 t['total_points']=h.total.sum();t['eligible_P99_units']=h.above_B.sum();t['tested_units']=h.fit_status.apply(lambda v:(v=='tested').sum())
 t['reject_units']=h.reject.sum();t['positive_units']=h.one_after_pp.apply(lambda v:(v>0).sum());t['min_pp']=h.one_after_pp.min();t['max_pp']=h.one_after_pp.max()
 t['branch']=branch;t['cohort']=key;t['n_units']=ngroup
 previous=old['Hamburg' if key=='Hamburg' else 'CosMx9']
 if key in old:
  eligible=set(h.old_pass.all().loc[t.index].loc[lambda v:v].index)
  assert eligible==set(previous.index)
  err=abs(t.loc[previous.index,'historical_pp']-previous.mean_excess_pp)
  assert err.max()<1e-8
  test=pd.DataFrame(dict(historical=previous.mean_excess_pp,reconstructed=t.loc[previous.index,'historical_pp'],abs_error=err,rank_recomputed=t.loc[previous.index,'historical_pp'].rank(ascending=False,method='min'),rank_historical=previous['rank']))
  assert np.array_equal(test.rank_recomputed,test.rank_historical)
  test.to_csv('qc/baseline_'+key+'.csv')
 t['historical_panel']=t.index.isin(previous.index);t['shared67']=t.index.isin(common)
 for lab,choose in [('all',np.ones(len(t),bool)),('historical',t.historical_panel),('shared67',t.shared67),('always_testable',t.tested_units==ngroup)]:
  v=t[choose].copy();v['panel']=lab;v['panel_size']=len(v)
  for k in metrics:v[k+'_rank']=v[k].rank(ascending=False,method='min')
  yield v.sort_values('one_after_pp',ascending=False).reset_index()
def bootstrap(a):
 out=[]
 for cohort,z in groups_for(a):
  if cohort not in ['Calgary17','Hamburg','CosMx9']:continue
  ids=z.unit.unique();q=z.pivot(index='unit',columns='gene',values='one_after_pp').loc[ids].dropna(axis=1)
  if cohort=='CosMx9':weights=(1-np.eye(len(ids)))/(len(ids)-1)
  else:
   runs=units.loc[ids,'run'].values if cohort=='Hamburg' else ids;ii,ls=pd.factorize(runs);n=len(ls)
   draw=np.random.default_rng(0 if cohort=='Hamburg' else 12).integers(n,size=(10000,n))
   weights=(draw[:,:,None]==ii[None,None,:]).sum(axis=1);weights=weights/weights.sum(1,keepdims=True)
  s=weights@q.values;j=q.columns.get_loc('GPX3');rank=(s>s[:,j,None]).sum(axis=1)+1
  out.append(pd.DataFrame({'cohort':cohort,'replicate':np.arange(len(rank)),'omitted':ids if cohort=='CosMx9' else '','one_after_pp':s[:,j],'rank':rank,'candidates':len(q.columns)}))
 return pd.concat(out,ignore_index=True)
def main(branches):
 out=[];allgp=[];status=[];cent=[]
 for branch in branches:
  a=read(branch)
  a.to_parquet(r/f'by_unit_{branch}.parquet',index=False,compression='zstd')
  if branch=='legacy':
   a.to_csv(r/'all_genes_by_unit.csv.gz',index=False)
   bootstrap(a).to_csv(r/'GPX3_bootstrap_and_LOO.csv',index=False)
  allgp.append(a[a.gene=='GPX3'])
  status.append(a.groupby(['branch','level','study','category']).size().rename('gene_unit_pairs').reset_index())
  for name,group0 in groups_for(a):out.extend(ranks(group0,name,branch))
  log('summary',branch)
 b=pd.concat(out,ignore_index=True);gp=pd.concat(allgp,ignore_index=True)
 b.to_parquet(r/'all_leaderboards.parquet',index=False,compression='zstd')
 field=['branch','cohort','panel','panel_size','gene','n_units','historical_pp_rank','raw_pp_rank','other_pp_rank','one_before_pp_rank','one_after_pp_rank','one_after_pp','gate_before_pp_rank','gate_after_pp_rank','gate_after_pp','legacy_layer_pp_rank','fdr_pp_rank','symmetric_pp_rank','cond_one_after_pp_rank','cond_one_after_pp','R_post_fraction_rank','post_by_outside_rank','samefold_one_after_pp_rank','positive_units','reject_units','tested_units']
 b=b[field+[j for j in b if j not in field]];b[b.gene=='GPX3'].to_csv(r/'GPX3_summary.csv',index=False,encoding='utf-8-sig')
 for version in ['all','historical']:
  v=b[(b.panel==version)&(b.gene=='GPX3')].copy()
  v['conditional_denominator']=[int(b[(b.branch==i.branch)&(b.panel==version)&(b.cohort==i.cohort)].cond_one_after_pp.notna().sum()) for i in v.itertuples()]
  v['post_by_outside_denominator']=[int(b[(b.branch==i.branch)&(b.panel==version)&(b.cohort==i.cohort)].post_by_outside.notna().sum()) for i in v.itertuples()]
  v.to_csv(r/f'GPX3_{version}_detail.csv',index=False,encoding='utf-8-sig')
 b[(b.branch=='legacy')&(b.panel=='all')].to_csv(r/'all_panel_ranking.csv',index=False,encoding='utf-8-sig')
 b[(b.branch=='legacy')&(b.panel=='historical')].to_csv(r/'fixed_panel_ranking.csv',index=False,encoding='utf-8-sig')
 b[(b.branch=='legacy')&(b.panel=='all')&(b.one_after_pp_rank<=10)].to_csv(r/'top10.csv',index=False,encoding='utf-8-sig')
 gp.to_csv(r/'GPX3_by_unit.csv',index=False,encoding='utf-8-sig')
 pd.concat(status).to_csv(r/'classification_totals.csv',index=False)
 print(b[(b.gene=='GPX3')&(b.panel=='all')][['branch','cohort','panel_size','raw_pp_rank','one_before_pp_rank','one_after_pp_rank','one_after_pp','gate_after_pp_rank','legacy_layer_pp_rank','cond_one_after_pp_rank']].round(4).to_string(index=False))
if __name__=='__main__':main(sys.argv[1:] or ['legacy','grid25','grid2','seed73'])
