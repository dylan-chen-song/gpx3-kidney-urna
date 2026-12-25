"""Reconstruct held-out GPX3 scores on original points and recompute the local excess independently."""
from train import *
from scipy import stats
from collections import Counter
def validate(p,sig):
 d=P('intermediate')/p;G=ng[p];k=folds(p)[0];q=np.load(d/f'calls{sig}.npz');n=sp.load_npz(d/'n.npz');y=sp.load_npz(d/'y.npz')
 tab=pd.read_parquet(d/'blocks.parquet');e=np.load(d/'exterior.npz');gg=e['g'];b=e['block'];bio=gg<G;g=gg[bio];bb=b[bio];s=q['bio'];neg=q['neg'][k]
 dist=e['dist'][gg==0];X=q['gp_single'];Y=s[g==0]
 testset=pd.read_csv(d/f'fit{sig}.csv',dtype={'unit':str},float_precision='round_trip');testset=testset[testset.gene=='GPX3']
 m=pd.read_parquet(d/('metrics_legacy.parquet' if sig=='2' else 'metrics_grid25.parquet'))
 out=[]
 for mode,z in [('single',X),('fold',Y)]:
  for _,h in testset[testset.model==mode].iterrows():
   valid=(tab.unit.values==h.unit) if h.unit!=pkgunit[p] else np.ones(len(tab),dtype=bool);ix=valid[b[gg==0]]
   sample=dist[ix&(z==2)];assert len(sample)==h.O and np.isfinite(sample).all()
   # Independently solve for the free location, then apply the fitted CDF to the ordered sample.
   from scipy.optimize import brentq
   def equation(loc):
    v=sample-loc;return 2*v.mean()/(v@v/len(v))-np.mean(1/v)
   xmin=sample.min();lo=xmin-max(1,sample.max()*2);hi=xmin-1e-10
   loc=brentq(equation,lo,hi);scale=np.sqrt(np.mean((sample-loc)**2)/2)
   t=np.sort(sample);F=-np.expm1(-.5*((t-loc)/scale)**2)
   ks=max((np.arange(1,len(t)+1)/len(t)-F).max(),(F-np.arange(len(t))/len(t)).max())
   assert abs(ks-h.ks)<1e-7
   r=dict(pkg=p,unit=h.unit,sigma=sig,reference=mode,O=h.O,n=len(t),ks=h.ks,ks_error=abs(ks-h.ks),p=h.p,loc_um=loc,scale_um=scale)
   if mode=='fold':
    size=len(tab);cnt=lambda ix:np.bincount(bb[ix],minlength=size)
    for cond in [False,True]:
     A=(y if cond else n)[:,:G];T=A[:,0].toarray().ravel();M=A.sum(axis=1).A1-T
     good=valid&(T>0)&(M>0);D=int(T[good].sum());O=int(cnt((s==2)&(g==0))[good].sum())
     expected=sum(float(tt)*float(oo)/float(mm) for tt,oo,mm in zip(T[good],cnt((s==2)&(g!=0))[good],M[good]))
     B=np.quantile(np.bincount(gg[~bio][(neg==2)&good[b[~bio]]]-G,minlength=n.shape[1]-G),.99)
     pp=100*(max(O-B,0)*int(h.p<.05)-expected)/D
     t0=m[(m.unit==h.unit)&(m.j==0)].iloc[0];prefix='cond_' if cond else ''
     assert D==t0[prefix+'D'] and abs(B-t0[prefix+'B5'])<1e-6 and abs(pp-t0[prefix+'one_after_pp'])<1e-7
     r[prefix+'delta_error']=abs(pp-t0[prefix+'one_after_pp'])
   out.append(r)
 return out
if __name__=='__main__':
 rows=[]
 for sig in sys.argv[1:] or ['2','2.5']:
  for p in pkgs:
   while not P('intermediate',p,'metrics_'+('legacy' if sig=='2' else 'grid25')+'.parquet').exists():time.sleep(2)
   rows.extend(validate(p,sig));log(p,sig,'confirmed')
 a=pd.DataFrame(rows);a.to_csv('qc/independent_GPX3.csv',index=False);print(a[['ks_error','delta_error','cond_delta_error']].max())
