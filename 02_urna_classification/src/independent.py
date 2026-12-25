"""Recalculate both estimands with the task's unmodified aggregation helper from the delivered tables."""
import sys,json
from pathlib import Path as P
import numpy as np,pandas as pd,pyarrow.parquet as pq
sys.path.insert(0,'kit')
from r5_local import aggregate
d=P('results')
def csv(f):return pd.read_csv(f,dtype={'unit':str,'slide':str})
def check():
 B=pd.read_parquet(d/'R5_blocks.parquet');U=csv(d/'R5_by_unit.csv');genes=csv(d/'gene_key.csv');out=[]
 R=csv(d/'R4_by_unit.csv').set_index('unit');ctrl=csv(d/'control_by_probe.csv')
 pts=pq.ParquetFile(d/'GPX3_points.parquet').read(columns=['unit','state','point_id']).to_pandas()
 assert pts.point_id.is_unique and len(pts)==R.N.sum()
 for unit,z in B.groupby('unit',sort=False):
  key=genes[genes.pkg==z.pkg.iat[0]];G=key.kind.ne('negative').sum();names=key.name.tolist();probes=names[G:]
  h=R.loc[unit];counts=pts.loc[pts.unit==unit,'state'].value_counts()
  assert all(h[c]==counts.get(c,0) for c in 'COU') and h.N==h.C+h.O+h.U
  ctr=ctrl[ctrl.unit==unit];b=np.quantile(ctr.O,.99)
  assert len(ctr)==len(probes) and abs(b-h.B)<1e-8 and abs(h.R-max(h.O-b,0))<1e-8 and abs(h.N-h.C-h.M_bg-h.R-h.U)<1e-8
  assert z.y.sum()==h.N and z.n.sum()==h.GPX3_total and z.block.is_unique
  L=len(z);calc=np.zeros((8,L),dtype='i8')
  go=[{} for _ in range(L)];neg=[dict.fromkeys(probes,0) for _ in range(L)]
  for batch in pq.ParquetFile(d/'sparse'/(unit+'.parquet')).iter_batches(500000):
   a=batch.to_pandas();g=a.gene.values;ii=a.block.values;valid=g<G
   assert (a.C+a.O+a.U==a.outside).all() and (a.outside<=a.total).all()
   for j,f in enumerate(['total','outside','O','U']):
    for k,sel in enumerate([g==0,(g>0)&valid]):
     calc[2*j+k]+=np.bincount(ii[sel],weights=a[f].values[sel],minlength=L).astype('i8')
   v=(a.O.values>0)&(g!=0)
   for i,y,c in zip(ii[v],g[v],a.O.values[v]):(go if y<G else neg)[i][names[y]]=int(c)
  assert np.array_equal(calc.T,z[['n','m','y','z','o','p','u','v']].values)
  def rows():
   for i in range(L):
    yield dict(block=i,**dict(zip(['n','m','y','z','o','p','u','v'],map(int,calc[:,i]))),other_by_gene=go[i],neg=neg[i])
  for cond in [False,True]:
   s=aggregate(rows(),probes,conditional=cond)
   m=U[(U.unit==unit)&(U.denominator==s['denominator'])].iloc[0]
   assert s['probe_other']==json.loads(m.probe_counts)
   deltas=[abs(s[k]-m[col]) for k,col in [('D','D'),('O','O5'),('expected_O','E1'),('U','U'),('expected_U','EU'),('delta_other_pp','delta1'),('delta_U_pp','deltaU'),('delta_cell_like_pp','deltaC')]]
   for method in ['p99','max','mean']:
    for k,col in [('B','B5'),('expected_sym','E2'),('delta_one_pp','delta2_one'),('delta_sym_pp','delta2_sym')]:
     deltas.append(abs(s[method][k]-m[col+('' if method=='p99' else '_'+method)]))
   assert max(deltas)<1e-6
   out.append(dict(unit=unit,denominator=s['denominator'],blocks=len(z),N=int(h.N),R4_error=abs(h.N-h.C-h.M_bg-h.R-h.U),decomposition_error=abs(m.delta0-m.delta1-m.deltaC-m.deltaU),max_helper_error=max(deltas),sparse_exact=True,conserved=True))
  print(unit,'OK',flush=True)
 q=csv('qc/R1_reproduction.csv').set_index('pkg')
 a=U[U.denominator=='all'].groupby('pkg')[['D','Y','E0']].sum()
 np.testing.assert_allclose(a,q.loc[a.index,['valid','observed','expected']],atol=1e-6,rtol=0)
 pd.DataFrame(out).to_csv('qc/count_conservation.csv',index=False)
 print('PASS 31 x 2; paired, sparse, probe and R1 checks')
if __name__=='__main__':check()
