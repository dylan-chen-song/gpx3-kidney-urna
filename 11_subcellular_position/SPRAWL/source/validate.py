import time, random, math,operator as op, functools, collections,numpy as np,pandas as pd,ast,types,copy
from pathlib import Path
import itertools
random.seed(94);np.random.seed(94)
def load(file,defs):
 body=ast.parse(Path('wheel/sprawl',file+'.py').read_text()).body
 for node in body:
  if isinstance(node,ast.ClassDef):node=next(x for x in node.body if getattr(x,'name','')=='filter_genes_by_count')
  if getattr(node,'name','') in defs:
   exec(compile(ast.Module(body=[node],type_ignores=[]),file,'exec'),globals())
p_med_cache={};ncr_mem={}
load('utils','score ncr p_med _calc_var_helper calc_var random_combination random_mean_pairs_angle random_mean_pairs_dist angle_between'.split())
load('metrics',['_peripheral','_central','_radial','_punctate'])
load('cell',['filter_genes_by_count'])
utils=types.SimpleNamespace(random_mean_pairs_angle=random_mean_pairs_angle,random_mean_pairs_dist=random_mean_pairs_dist)
class Poly:
 def __init__(self,poly):
  self.boundary=self; self.a=poly;self.b=np.roll(poly,1,axis=0)-poly
 def distance(self,t):
  den=np.sum(self.b*self.b,axis=1)
  w=np.clip(((t-self.a)*self.b).sum(axis=1)/np.maximum(den,1e-20),0,1)
  return np.linalg.norm(t-(self.a+self.b*w[:,None]),axis=1).min()
shapely=types.SimpleNamespace(geometry=types.SimpleNamespace(Polygon=Poly,Point=np.array))
class Cell:
 filter_genes_by_count=filter_genes_by_count
def variance(m,n):
 return (n+1)*(n-m)/(n-1)**2/(m+2)*(1 if m%2 else m/(m+1))
errs=[]
for n in range(2,15):
 for m in range(1,n):
  truevar=np.var([score(np.median(t),n) for t in itertools.combinations(range(1,n+1),m)])
  errs.append([abs(truevar-variance(m,n)),abs(truevar-calc_var(m,n))])
print('variance exact enumeration vs optimized and v0.5 max errors',len(errs),np.max(errs,axis=0),flush=True)
results=[];paired=[]
for path in ['C1/1','E1/1','E4/1','W1/1']:
 tx=np.fromfile('cache/'+path+'.tx','d,d,i,i'); poly=np.fromfile('cache/'+path+'.poly','d,d,i,i')
 genes=Path('cache',path[:2],'genes.txt').read_text().splitlines()
 a=np.fromfile('stats/'+path+'.bin','i,i,i,i,f,f,f,f,f,f,f')
 first=np.unique(a['f0'][np.isfinite(a['f7'])&(a['f2']==2)&(a['f3']>25)],return_counts=True)
 ids=first[0][np.argsort(abs(first[1]-4))[:8]]
 for h,id in enumerate(ids):
  t=tx[tx['f2']==id];b=poly[poly['f2']==id];v=a[a['f0']==id]
  t=t[np.isin(t['f3'],v['f1'])]
  if path.startswith('W'):
   u,ix,ct=np.unique(t,return_counts=True,return_index=True);t=np.repeat(u,ct//2)
  cell=Cell();cell.zslices=[0];cell.cell_id=id;cell.annotation='QC'
  cell.boundaries={0:np.c_[b['f0'],b['f1']]};cell.spot_coords={0:np.c_[t['f0'],t['f1']]};cell.spot_genes={0:t['f3']};cell.n=len(t)
  cell.gene_counts=collections.Counter(t['f3']);cell.genes=sorted(cell.gene_counts);cell.gene_vars={k:variance(m,len(t)) for k,m in cell.gene_counts.items()}
  for i,fn in enumerate([_peripheral,_central]):
   ref=fn(cell).sort_values('gene');assert np.array_equal(ref.gene,v['f1'])
   diff=np.abs(ref.score.values-v['f'+str(i+4)])
   results.append((path,id,i,len(diff),sum(diff<1e-6),diff.max()))
  if h<2:
   for i,fn in enumerate([_radial,_punctate]):
    ref=fn(copy.deepcopy(cell),1000,4).set_index('gene')
    for r in v[v['f2']==2]:
     paired.append((path,id,i,r['f1'],ref.loc[r['f1'],'score'],r['f'+str(i+7)]))
 print(path,len(results),len(paired),flush=True)
u=pd.DataFrame(results,columns='path cell metric n exact1e6 maxdiff'.split());u.to_csv('validation_ranks.csv',index=False)
print(u.groupby('path')[['n','exact1e6']].sum())
z=pd.DataFrame(paired,columns='path cell metric geneID official optimized'.split());z.to_csv('validation_pairs.csv',index=False)
print('m2 mean abs deviation',abs(z.official-z.optimized).mean(),'correlation',z.official.corr(z.optimized))
