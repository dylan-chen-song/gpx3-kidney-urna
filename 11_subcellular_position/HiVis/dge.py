from engine import *
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import scipy.stats as st
files=sorted(Path('input').glob('*.npz'))
sets=defaultdict(list)
for f in files:
 c,k,s=f.stem.split('--');d=np.load(f);sets[c,k].append((c,k,s,d['genes'],d['X']))
tasks=[]
for (c,k),v in sets.items():
 assert all(np.array_equal(t[3],v[0][3]) for t in v)
 tasks.extend(v);tasks.append((c,k,'pooled',v[0][3],sum(t[-1] for t in v)))
def worker(t):
 c,k,s,G,X=t
 r=run(*X,G);r.insert(0,'sample',s);r.insert(0,'contrast',k);r.insert(0,'cohort',c)
 assert len(r)==len(G)
 for idx in [list(G).index('GPX3'),np.argmax(X.sum(axis=0))]:
  a,b=X[:,idx];v=st.fisher_exact([[a,X[0].sum()-a],[b,X[1].sum()-b]]).pvalue
  if a+b>0:assert np.isclose(v,r.pval[idx],atol=1e-260,rtol=1e-6)
 return r
if __name__=='__main__':
 import multiprocessing as mp
 print(len(tasks),flush=True)
 with mp.get_context('fork').Pool(5) as pool:
  out=[]
  for i,r in enumerate(pool.imap(worker,tasks)):
   out.append(r)
   if i%10==0: print('DONE',i,flush=True)
 a=pd.concat(out,ignore_index=True)
 a.to_csv('genes.csv.gz',index=False)
 a[a.gene=='GPX3'].to_csv('GPX3_dge.csv',index=False)
 print('Finished',len(a),flush=True)
