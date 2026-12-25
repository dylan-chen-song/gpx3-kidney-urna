from pathlib import Path
import pandas as pd,numpy as np
D=Path(__file__).resolve().parents[1];I=D/'inputs';R=D/'results'
def save(z,name):z.to_csv(R/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.13g')
q=pd.read_parquet(I/'field_counts.parquet');g=pd.read_csv(I/'gates.csv.gz')
g=g[g.pkg.isin(q.pkg.unique())].copy()
assert g.groupby('pkg').gene.nunique().sum()==len(g)
q=q.merge(g[['pkg','j','gene','keep']],on=['pkg','j'],validate='m:1');assert q.gene.notna().all()
q['study']=np.where(q.pkg.str.startswith('C'),'Calgary','Edinburgh')
# Against all 389 previous fields and both PT arms, independently of aggregate output.
a=pd.read_parquet(I/'reference_rings.parquet')
a=a[(a.pkg.str.startswith('C')|a.scale.ne(.120280945))&(a.state!='Random')].copy()
a['arm']=np.where(a.state=='PT','low','high')
a['total']=a.inside+a.extra+a.celllike+a.unscored
a['observed']=a.extra-a.unmatched_extra
a['bio']=a.total+a.bg_other+a.bg_pass
fk=['pkg','sample','fov','arm'];vals=['total','extra','expected','observed']
ref=a.groupby(fk)[vals+['bio','bg_pass']].sum()
r=q[q.gene=='GPX3'].set_index(fk)[vals].copy()
r['bio']=q.groupby(fk).total.sum();r['bg_pass']=q.groupby(fk).extra.sum()-r.extra
check=r.join(ref,rsuffix='_ref',how='outer').fillna(0)
for j in vals+['bio','bg_pass']:assert np.allclose(check[j],check[j+'_ref'],atol=1e-7,rtol=1e-11),j
assert len(check)==778
save(check.reset_index(),'field_verification')
idx=['study','pkg','sample','gene','keep'];ct=['total','matched','unique_points','raw_other','observed','extra','expected','centers']
s=q.groupby(idx+['arm'],as_index=False)[ct].sum()
s['excess_pp']=(100*(s.observed-s.expected)/s.total).where((s.total>0)&(s.matched>0))
s['observed_pct']=100*s.observed/s.total;s['expected_pct']=100*s.expected/s.total
l=s[s.arm=='low'].set_index(idx).drop(columns='arm').add_prefix('ref_')
h=s[s.arm=='high'].set_index(idx).drop(columns='arm').add_prefix('inj_')
d=l.join(h,how='outer',validate='1:1').reset_index()
d['delta_pp']=d.inj_excess_pp-d.ref_excess_pp;d['down']=d.delta_pp<0;d['up']=d.delta_pp>0;d['tie']=d.delta_pp==0
d['ref_positive']=d.ref_excess_pp>0;d['inj_positive']=d.inj_excess_pp>0
d['min_points']=d[['ref_unique_points','inj_unique_points']].min(axis=1)
d['valid']=d.delta_pp.notna()
x=d[d.gene=='GPX3'].merge(pd.read_csv(R/'GPX3_30.csv'),on=['study','pkg','sample'],validate='1:1')
assert len(x)==30
for i,j in [('low','ref_excess_pp'),('high','inj_excess_pp'),('delta','delta_pp')]:assert np.allclose(x[i],x[j],atol=1e-8,rtol=1e-8)
save(x[['study','pkg','sample','low','ref_excess_pp','high','inj_excess_pp','delta','delta_pp']],'GPX3_check')
save(d,'all_gene_patient_pairs')
def tally(u):
 return u.groupby('gene').agg(patients=('sample','size'),evaluable=('valid','sum'),down=('down','sum'),up=('up','sum'),tie=('tie','sum'),pass_patients=('keep','sum'),ref_positive=('ref_positive','sum'),inj_positive=('inj_positive','sum'),median_delta_pp=('delta_pp','median'),min_delta_pp=('delta_pp','min'),max_delta_pp=('delta_pp','max'),min_unique_points=('min_points','min'),median_ref_pp=('ref_excess_pp','median'),median_inj_pp=('inj_excess_pp','median'))
v=tally(d).join(g.groupby('gene').agg(packages=('pkg','size'),passed=('keep','sum')))
for study in ['Calgary','Edinburgh']:
 w=tally(d[d.study==study]);v=v.join(w[['evaluable','down','median_delta_pp','ref_positive','inj_positive']].add_prefix(study+'_'))
v['shared']=v.packages.eq(8);v['all_pass']=v.passed.eq(8);v['complete']=v.evaluable.eq(30);v['down30']=v.down.eq(30)
v['same_positive_pattern']=v.down30&v.ref_positive.eq(30)&v.inj_positive.eq(30)
v=v.reset_index().sort_values(['down30','complete','down','median_delta_pp','gene'],ascending=[False,False,False,True,True])
assert len(v)==989 and v.shared.sum()==960 and v.all_pass.sum()==203
assert (v.down+v.up+v.tie==v.evaluable).all()
save(v,'panel_summary');save(v[v.down30],'all30');save(v[v.down30&v.all_pass],'all30_pass')
save(d[d.gene.isin(v.loc[v.down30,'gene'])],'all30_patient_pairs')
save(d.pivot(index='gene',columns='sample',values='delta_pp').reset_index(),'delta_matrix')
dist=[]
for key,u in [('shared',v[v.shared]),('complete',v[v.complete]),('pass_complete',v[v.complete&v.all_pass])]:
 for i,n in u.down.value_counts().reindex(range(31),fill_value=0).items():dist.append([key,len(u),i,n])
save(pd.DataFrame(dist,columns=['panel','denominator','down_patients','genes']),'distribution')
print(v[['shared','all_pass','complete','down30','same_positive_pattern']].sum())
print('pass complete',sum(v.complete&v.all_pass),'all down pass',sum(v.all_pass&v.down30))
print(v[['gene','passed','down','evaluable','ref_positive','inj_positive','median_delta_pp','max_delta_pp','min_unique_points']].head(26).round(4).to_string(index=False))
print(v[v.down30].gene.tolist())
print(v[v.complete].down.value_counts().sort_index().tail(8))
