from train import *
from scipy import stats
def test(dist):
 d=dist[np.isfinite(dist)]
 info=dict(distance_n=len(d),no_distance=len(dist)-len(d),mean_um=d.mean() if d.size else np.nan)
 if len(d)<10 or d.sum()==0 or d.max()==d.min():return {**info,'fit_status':'insufficient' if len(d)<10 else 'degenerate'}
 try:
  loc,scale=stats.rayleigh.fit(d)
  ks,pv=stats.kstest(d,'rayleigh',args=(loc,scale))
  if not np.isfinite([loc,scale,ks,pv]).all():raise ArithmeticError()
  return {**info,'fit_status':'tested','loc_um':loc,'scale_um':scale,'ks':ks,'p':pv}
 except Exception as exc:return {**info,'fit_status':type(exc).__name__}
def scopes(p):
 return [(u,[u]) for u in groups(p)]+([(pkgunit[p],groups(p))] if p.startswith('C') else [])
def fit(p,sig):
 d=P('intermediate')/p;path=d/f'fit{sig}.csv'
 if path.is_file():return
 ext=np.load(d/'exterior.npz');tab=pd.read_parquet(d/'blocks.parquet');bi=ext['g']<ng[p];g=ext['g'][bi];dd=ext['dist'][bi];b=ext['block'][bi]
 q=np.load(d/f'calls{sig}.npz');case=q['bio'];gg=q['gp_single'];fl=folds(p);G=ng[p]
 names=genes(p)[:G];rows=[]
 for u,ids in scopes(p):
  take=tab.unit.isin(ids).values[b]
  for scenario,calls in [('fold',case),('single',gg)]+([('grid2',q['grid2'])] if sig=='2' else []):
   if scenario=='single':
    target=take[g==0]&(gg==2);dis=dd[g==0][target];idx=[0,len(dis)];count=1
   else:
    select=np.flatnonzero(take&(calls==2));sel=select[np.argsort(g[select],kind='stable')];dis=dd[sel]
    idx=np.r_[0,np.bincount(g[sel],minlength=G).cumsum()];count=G
   for j in range(count):
    rs=test(dis[idx[j]:idx[j+1]])
    rows.append(dict(pkg=p,unit=u,model=scenario,gene=names[j],j=j,fold=fl[j] if scenario!='single' else -1,O=idx[j+1]-idx[j],**rs))
 a=pd.DataFrame(rows);a['q_bh']=np.nan
 for _,z in a[a.fit_status=='tested'].groupby(['unit','model']):
  if z.model.iat[0]!='single':a.loc[z.index,'q_bh']=stats.false_discovery_control(z.p.to_numpy())
 a.to_csv(path.with_suffix('.tmp'),index=False);path.with_suffix('.tmp').replace(path)
 log(p,sig,len(a),'fitted',a.fit_status.value_counts().to_dict())
if __name__=='__main__':
 import concurrent.futures as cf
 with cf.ProcessPoolExecutor(4) as pool:
  todo=[(p,s) for s in (sys.argv[1:] or ['2','2.5']) for p in pkgs];jobs=[]
  while todo:
   for p,s in todo.copy():
    if P(f'intermediate/{p}/calls{s}.npz').exists():
     jobs.append(pool.submit(fit,p,s));todo.remove((p,s))
   if todo:time.sleep(2)
  for f in jobs:f.result()
