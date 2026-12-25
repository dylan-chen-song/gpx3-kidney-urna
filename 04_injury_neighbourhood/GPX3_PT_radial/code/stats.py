from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
D=Path(__file__).resolve().parents[1]; I=D/'inputs';R=D/'results';R.mkdir(exist_ok=True)
def save(t,name):t.to_csv(R/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.12g')
def exact(d):
 d=d[d!=0];n=len(d)
 if not n:return 1.
 ranks=np.rint(2*rankdata(abs(d))).astype(int); m=sum(ranks);w=sum(ranks[d>0])
 counts=[1]+[0]*m
 for r in ranks:
  for i in range(m-r,-1,-1):counts[i+r]+=counts[i]
 assert sum(counts)==2**n
 p=sum(v for j,v in enumerate(counts) if abs(2*j-m)>=abs(2*w-m))/2**n
 if n<=17:
  sums=np.zeros(1,dtype=int)
  for r in ranks:sums=np.r_[sums+r,sums-r]
  assert p==(np.abs(sums)>=abs(2*w-m)).mean()
 return p
def holm(p):
 a=np.array(p);idx=np.argsort(a);z=np.empty_like(a)
 z[idx]=np.minimum(1,np.maximum.accumulate(a[idx]*np.arange(len(a),0,-1)));return z
rng=np.random.default_rng(20261220)
a=pd.read_parquet(I/'rings.parquet');a['study']=np.where(a.pkg.str.startswith('E'),'Edinburgh','Calgary')
a['image']=np.where(a.pkg.eq('E4'),a['sample'],a.pkg)
a['total']=a.inside+a.extra+a.celllike+a.unscored;a['bio']=a.total+a.bg_other+a.bg_pass
a['area']=np.pi*(2*a.um-1)*a.centers
a['native']=a.pkg.str.startswith('C')|a.scale.ne(.120280945)
counts='area total bio inside extra celllike unscored expected unmatched_extra bg_pass bg_other'.split()
def metrics(d):
 d=d.copy()
 for k in ['total','inside','extra']:
  d[k+'_CPM']=1e6*d[k]/d.bio
  d[k+'_density']=d[k]/d.area
 d['extra_pct']=100*d.extra/d.total
 d['excess_pp']=100*(d.extra-d.unmatched_extra-d.expected)/d.total
 d['ring_bg_pp']=d.extra_pct-100*d.bg_pass/(d.bg_other+d.bg_pass)
 return d
keys=['study','pkg','sample']
main=a[a.native].copy()
assert not main.duplicated(['pkg','fov','state','um']).any()
q=pd.read_csv(I/'check_fields.csv')
assert len(q)==389 and q.groupby(q.pkg.str[0]).random.sum().eq(10000).all()
assert pd.read_csv(I/'crosscheck.csv').verified.all()
compare=pd.read_csv(I/'samples.csv').query('study in ["Calgary","Edinburgh"]')
c=q.groupby(keys[1:])[['bio_n','g_n','g_pass','g_C','g_U','expected']].sum()
for k in c:assert np.allclose(c[k],compare.set_index(keys[1:]).loc[c.index,k],rtol=1e-8)
save(q.groupby(['pkg','sample'],as_index=False).sum(numeric_only=True).drop(columns='fov'),'coverage')
indiv=metrics(main.groupby(keys+['state','um'],as_index=False)[counts+['centers']].sum());save(indiv,'per_sample_rings')
images=metrics(main.groupby(['study','image','state','um'],as_index=False)[counts+['centers']].sum());save(images,'per_image_rings')
curves=images.groupby(['study','state','um'],as_index=False)[['total_density','inside_density','extra_density','extra_pct','excess_pp','ring_bg_pp']].mean()
for v in ['total','inside','extra']:
 den=v+'_density'
 ref=curves[curves.state=='Random'].set_index(['study','um'])[den]
 curves[v+'_ratio']=np.log1p(curves[den])/np.log1p(ref.where(ref>0).loc[pd.MultiIndex.from_frame(curves[['study','um']])].to_numpy())
save(curves,'curves')
targets=['total_CPM','inside_CPM','extra_CPM','extra_pct','excess_pp']
old=pd.read_csv(I/'grid_paired.csv').query('analysis=="main" and study!="Hamburg"').set_index(keys)
summ=[];all_groups=[];individual=[];states=[]
for method,b,low,high in [('primary',main,0,50),('project_scale',a[a.scale==.120280945],0,50),('0-10',main,0,10),('10-25',main,10,25),('25-50',main,25,50)]:
 u=b[(b.um>low)&(b.um<=high)&(b.state!='Random')].copy()
 u['n']=u.centers*(u.um==low+1)
 states.append(metrics(u.groupby(keys+['state'],as_index=False)[counts+['n']].sum()).assign(method=method))
 u['arm']=np.where(u.state=='PT','low','high')
 g=metrics(u.groupby(keys+['arm'],as_index=False)[counts+['n']].sum());all_groups.append(g.assign(method=method))
 L=g[g.arm=='low'].set_index(keys);H=g[g.arm=='high'].set_index(keys)
 assert L.index.equals(H.index) and len(L)==30
 for j in targets+['ring_bg_pp','extra_density','total_density','inside_density']:
  s=pd.DataFrame(dict(low=L[j],high=H[j],delta=H[j]-L[j],low_centers=L.n,high_centers=H.n)).assign(metric=j,method=method)
  if j in targets:s['old_delta']=old['delta_'+j];s['opposite_sign']=(s.delta*s.old_delta<0).where(s.old_delta.notna())
  individual.append(s.reset_index())
  for study,h in s.groupby(level='study'):
   for k in (['all','same_samples'] if method=='primary' and j in targets else ['all']):
    v=h if k=='all' else h[h.old_delta.notna()]
    d=v.delta.to_numpy();assert np.isfinite(d).all()
    row=dict(study=study,method=method,cohort=k,metric=j,n=len(d),median_low=v.low.median(),median_high=v.high.median(),median_delta=np.median(d),down=sum(d<0),up=sum(d>0),equal=sum(d==0))
    if k=='same_samples':row.update(old_median_delta=v.old_delta.median(),old_down=(v.old_delta<0).sum(),sign_switches=v.opposite_sign.sum())
    if method=='primary' and k=='all' and j in targets:
     row['p_exact']=exact(d);row['CI_low'],row['CI_high']=np.quantile(np.median(rng.choice(d,(20000,len(d))),axis=1),[.025,.975])
    summ.append(row)
r=pd.DataFrame(summ);ix=r.p_exact.notna();assert ix.sum()==10;r.loc[ix,'p_Holm']=holm(r.loc[ix,'p_exact'])
save(r[ix],'primary');save(r[~ix].dropna(axis=1,how='all'),'descriptive');save(pd.concat(all_groups),'pooled_arms');save(pd.concat(states),'states')
ds=pd.concat(individual);save(ds,'paired');save(ds[(ds.method=='primary')&ds.old_delta.notna()],'grid_crosswalk')
print(r[ix].iloc[:,[0,3,4,5,6,7,8,11,12,13,-1]].round(5).to_string(index=False))
print(r[r.metric.isin(['extra_pct','excess_pp','ring_bg_pp'])][['study','method','cohort','metric','n','median_delta','down','old_median_delta','sign_switches']].round(2).to_string(index=False))
ts=states[0].query('study=="Edinburgh"').set_index(['sample','state'])
desc=[]
for j in ['extra_pct','excess_pp','extra_CPM','extra_density','total_density']:
 d=ts[j].unstack('state')
 for other in ['Injured','Inflammatory']:
  x=d[other]-d.PT
  desc.append([j,other,len(x),d.PT.median(),d[other].median(),x.median(),(x<0).sum(),(x>0).sum()])
save(pd.DataFrame(desc,columns='metric state n PT_median other_median median_delta down up'.split()),'Edinburgh_states')
