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
for x,col in [('outside','outside_pct'),('O','other_pct'),('U','U_pct'),('C','C_pct'),('R','bg_pct'),('R_post','post_pct')]:d[col]=100*d[x]/d.total
d['local_pp']=100*(d.R5_post-d.E1)/d.total
for key in ['one_after_pp','other_pp','one_before_pp','symmetric_pp','one_upper_pp','gate_after_pp','raw_pp']:d[key+'_N']=d[key]*d.D/d.total
d['tested']=d.fit_status.eq('tested');d['kept']=d.above_B & d.reject
g=d.groupby(['study','gene']);s=g[['total','outside','C','O','U','R','R_post','D','R5_post','E1','tested','kept']].sum()
cols=['cpm','outside_pct','other_pct','U_pct','C_pct','bg_pct','post_pct','local_pp','one_after_pp','other_pp_N','one_before_pp_N','symmetric_pp_N','one_upper_pp_N','gate_after_pp_N','raw_pp_N','coverage']
s=s.join(g[cols].mean());s['n_units']=g.size();s['fold']=g.fold.first();s['pooled_other_pct']=100*s.O/s.total;s['pooled_local_pp']=100*(s.R5_post-s.E1)/s.total
s=s.reset_index();assert len(s)==3429 and s.gene.nunique()==1346 and g.fold.nunique().max()==1
for col in ['other_pct','post_pct','local_pp','one_after_pp','symmetric_pp_N','other_pp_N']:s[col+'_rank']=s.groupby('study')[col].rank(ascending=False,method='min').astype(int)
assert s.groupby('study').n_units.nunique().eq(1).all()
s.to_csv('results/00_frozen.csv',index=False)
P('results/00_frozen.sha256').write_text(sha('results/00_frozen.csv')+'  results/00_frozen.csv\n')
d[['study','pkg','unit','gene','fold','total','outside','O','C','U','B','R','R_post','D','B5','R5_post','E1','fit_status','p']+cols].to_csv('results/00_units.csv.gz',index=False,compression={'method':'gzip','mtime':0})
print(s.query("gene=='GPX3'")[['study','total','other_pct','other_pct_rank','post_pct','post_pct_rank','local_pp','local_pp_rank','symmetric_pp_N_rank']].to_string(index=False))
# Washington FOV bootstrap with re-aggregation of matched controls, fixed scores/fit
wf=P('inputs/W_fov_block_totals.csv')
if not wf.exists():
 t=P(os.environ['AG'])/'intermediate/W1';tab=pd.read_parquet(t/'blocks.parquet');ext=np.load(t/'exterior.npz');calls=np.load(t/'calls2.npz')
 b=ext['block'];gi=ext['g'];bio=gi<1000;fold=int(a.query("gene=='GPX3'").fold.iloc[0])
 T=sp.load_npz(t/'n.npz');x=T[:,0].toarray().ravel();y=T[:,1:1000].sum(1).A1
 def counts(b,m):return np.bincount(b[m],minlength=len(x))
 O=calls['bio']==2;o=counts(b[bio],O&(gi[bio]==0));rest=counts(b[bio],O&(gi[bio]>0))
 ok=(x>0)&(y>0);neg=calls['neg'][fold]==2
 Z=sp.csr_matrix((np.ones(neg.sum(),int),(b[~bio][neg],gi[~bio][neg]-1000)),shape=(len(tab),T.shape[1]-1000))
 F=pd.DataFrame(dict(fov=tab.fov,n=x,o=o,match=o*ok,e=x*rest/np.maximum(1,y)))
 F=pd.concat([F,pd.DataFrame(Z.toarray()*ok[:,None]).add_prefix('neg')],axis=1).groupby('fov').sum()
 F.to_csv(wf)
F=pd.read_csv(wf);assert len(F)==205
def calculate(w):
 n,o,m,e=(w@F[['n','o','match','e']].values).T
 B=np.quantile(w@F.filter(regex='^neg').values,.99,axis=1)
 return np.c_[100*o/n,100*(np.maximum(0,m-B)-e)/n]
point=calculate(np.ones((1,205)))[0]
assert np.allclose(point,s.query("study=='Washington' and gene=='GPX3'")[['other_pct','local_pp']].values[0])
v=calculate(np.random.default_rng(12).multinomial(205,np.full(205,1/205),size=10000))
ci=pd.DataFrame([point,*np.quantile(v,[.025,.975],axis=0)],columns=['other_pct','local_pp'],index=['estimate','FOV_p025','FOV_p975']);ci.to_csv('results/00_Washington_GPX3_interval.csv');print(ci)
