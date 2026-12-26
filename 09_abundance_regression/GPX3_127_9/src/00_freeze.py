from pathlib import Path as P
import pandas as pd, numpy as np, hashlib,os,scipy.sparse as sp
def sha(f):return hashlib.sha256(P(f).read_bytes()).hexdigest()
assert sha('PROTOCOL.md')==P('protocol.sha256').read_text().split()[0]
fn='inputs/by_unit_legacy.parquet'
assert sha(fn)=='bb810ea88125427a95cc823f7341aa7e751b73d5a6db85ecc126e1cb4d1b8658'
d=pd.read_parquet(fn).query('level=="package"').copy()
assert len(d)==13116 and set(d.model)=={'fold'} and not d.duplicated(['pkg','gene']).any()
assert (d.C+d.O+d.U==d.outside).all() and (d.total>=d.outside).all() and (d.total>0).all()
assert np.allclose(d.R5_post,np.maximum(0,d.O_matched-d.B5)*(d.p<.05)) and np.allclose(d.R_post,np.maximum(0,d.O-d.B)*(d.p<.05))
assert np.allclose(d.one_after_pp*d.D/100,d.R5_post-d.E1)
q=pd.read_csv('inputs/thresholds.csv',dtype={'unit':str}).query("weight=='tx' and sigma==2 and fold>=0")
assert len(q)==310 and q.groupby(['pkg','unit']).fold.nunique().eq(10).all() and q['T'].notna().all()
r=pd.read_csv('inputs/unit_counts.csv',dtype={'unit':str}).set_index('unit')
for u,a in d.groupby('unit'):
 z=r.loc[u];v=a[a.gene=='GPX3'].iloc[0]
 assert (np.array([v.total,v.outside,a.total.sum()-v.total,a.outside.sum()-v.outside])*z.multiplicity==z[['GPX3_n','GPX3_out','other_n','other_out']].values).all()
w=pd.read_csv('inputs/W1_raw.csv');assert (w.raw==2*w.corrected).all() and w.raw.sum()==94805022
f=pd.read_csv('inputs/Washington_205FOV_QC.csv');assert set(f.fov)==set(range(1,206)) and len(f)==205 and f.gp.sum()==917910 and f.ext.sum()==259001
a=d.query('pkg=="W1"');assert a.set_index('gene').total.eq(w.set_index('target').corrected.reindex(a.gene)).all()
d['cpm']=1e6*d.total/d.groupby('pkg').total.transform('sum')
d['pass_full']=(d.total>d.B_total)&(d.p<.05)
assert (d.loc[d.pass_full,'fit_status']=='tested').all()
d['kept_O']=d.O*d.pass_full
d['full_pp']=d.legacy_layer_pp*d.D/d.total
d['matched_kept']=d.O_matched*d.pass_full
d['expected_kept']=d.matched_kept-d.legacy_layer_pp*d.D/100
assert d.expected_kept.min()>-1e-6 and (d.expected_kept-d.E1).max()<1e-6
for col,raw in [('other_pct','O'),('retained_pct','kept_O'),('U_pct','U')]:d[col]=100*d[raw]/d.total
d['alt_pp']=d.gate_after_pp*d.D/d.total
d['conservative_pp']=d.one_after_pp*d.D/d.total
d['testable']=d.fit_status.eq('tested')
cols=['other_pct','retained_pct','full_pp','cpm','U_pct','coverage','legacy_layer_pp','alt_pp','conservative_pp']
d[['study','pkg','unit','gene','fold','total','outside','C','O','U','B_total','distance_n','fit_status','p','pass_full','kept_O','D','matched_kept','expected_kept']+cols].to_csv('results/00_unit.csv.gz',index=False,compression={'method':'gzip','mtime':0})
g=d.groupby(['study','gene'])
s=g[cols].mean().join(g[['total','outside','C','O','U','pass_full','testable','kept_O','D']].sum())
s['pooled_pp']=100*(g.matched_kept.sum()-g.expected_kept.sum())/s.total
s['units']=g.size();s['fold']=g.fold.first();s=s.reset_index()
assert len(s)==3429 and s.gene.nunique()==1346 and s.total.sum()==391135335
for c in ['other_pct','retained_pct','full_pp']:s[c+'_rank']=s.groupby('study')[c].rank(ascending=False,method='min').astype(int)
s['positive']=s.full_pp.gt(0).astype(int);s['n_studies']=s.groupby('gene').study.transform('size');s['n_positive']=s.groupby('gene').positive.transform('sum')
s['set127']=s.n_positive.ge(3).astype(int);s['set9']=s.n_positive.eq(4).astype(int)
old=pd.read_csv('inputs/previous.csv',encoding='utf-8-sig').set_index('gene')
for st,b in s.groupby('study'):
 assert np.allclose(b.full_pp,old.loc[b.gene,'full_'+st],rtol=1e-10,atol=1e-11) and (b.n_positive.values==old.loc[b.gene,'full_positive'].values).all()
 assert (b.pass_full.values==old.loc[b.gene,'pass_units_'+st].values).all()
a=s.drop_duplicates('gene')
assert (len(a[a.n_studies>=3]),len(a[a.n_studies==4]),a.set127.sum(),a.set9.sum())==(879,217,127,9)
s.to_csv('results/00_frozen.csv',index=False)
P('results/00_frozen.sha256').write_text(sha('results/00_frozen.csv')+'  results/00_frozen.csv\n')
print(pd.crosstab(a.n_studies,a.n_positive));print(s.query("gene=='GPX3'")[['study','other_pct','retained_pct','full_pp','full_pp_rank']])
