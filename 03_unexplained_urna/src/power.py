from fit import *
rows=[];curves=[]
for p in pkgs:
 d=P('intermediate')/p;tab=pd.read_parquet(d/'blocks.parquet')
 ext=np.load(d/'exterior.npz');g=ext['g'];a=np.load(d/'calls2.npz')['bio'][g[g<ng[p]]==0]
 gp=g==0;y=ext['dist'][gp];b=ext['block'][gp]
 for u,ids in scopes(p):
  idx=(a==2)&tab.unit.isin(ids).values[b];dist=y[idx];assert np.isfinite(dist).all() and len(dist)>=500
  rng=np.random.default_rng(int(hashlib.sha256(('12|'+u).encode()).hexdigest()[:8],16))
  t=test(dist);pars=t['loc_um'],t['scale_um']
  q=np.linspace(.0,1.,501);v=np.quantile(dist,q)
  curves.append(pd.DataFrame(dict(pkg=p,unit=u,probability=q,distance_um=v,fit=stats.rayleigh.cdf(v,*pars))))
  for j in range(100):
   x=rng.choice(dist,500,replace=False);rows.append(dict(pkg=p,unit=u,rep=j,**test(x)))
a=pd.DataFrame(rows);a.to_csv('results/GPX3_fixed500_draws.csv',index=False)
a['reject']=a.p<.05
print(a.groupby('unit').reject.mean().describe())
a.groupby(['pkg','unit']).agg(rejected_fraction=('reject','mean'),median_KS=('ks','median')).to_csv('results/GPX3_fixed500.csv')
pd.concat(curves,ignore_index=True).to_csv('figures/GPX3_CDF.csv',index=False)
