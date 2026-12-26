import numpy as np,pandas as pd,math,os
from pathlib import Path
rng=np.random.default_rng(43634)
d=pd.read_csv('All_samples.csv.gz')
s=d[d.cohort!='W'].copy()
rows=[]
for (co,sc,metric),v in s.groupby(['cohort','scope','metric']):
 t=v.pivot(index='gene',columns='unit',values='mean')
 n=t.count(axis=1);pos=(t>0).sum(axis=1);neg=(t<0).sum(axis=1)
 def sign(a,b):
  if a+b==0:return 1
  return min(1,2*sum(math.comb(a+b,i) for i in range(min(a,b)+1))/2**(a+b))
 p=np.array([sign(a,b) for a,b in zip(pos,neg)]);order=p.argsort();q=np.zeros_like(p)
 q[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]
 a=pd.DataFrame(dict(cohort=co,scope=sc,metric=metric,gene=t.index,n=n,positive=pos,negative=neg,sample_equal_mean=t.mean(axis=1),median=t.median(axis=1),sign_p=p,sign_BH=q))
 g=t.loc['GPX3'].dropna().values
 a.loc['GPX3',['GPX3_lo','GPX3_hi']]=np.quantile(rng.choice(g,(50000,len(g))).mean(axis=1),[.025,.975])
 rows.append(a)
r=pd.concat(rows,ignore_index=True);r.to_csv('sample_sign.csv',index=False)
print(r[(r.gene=='GPX3')&(r.metric=='Peripheral')].to_string(index=False))
f=pd.read_csv('GPX3_FOV.csv');w=f[(f.pkg=='W1')&(f.scope=='PT')&(f.metric=='Peripheral')]; print('W >=10 n neg',sum(w.cells>=10),sum((w.cells>=10)&(w['mean']<0)))
print('W leave one out',((w['mean']@w.cells-w['mean']*w.cells)/(w.cells.sum()-w.cells)).agg(['min','max']))
print('W coverage')
z=pd.read_csv('GPX3_subtypes.csv');y=z[z.pkg=='W1'];print(y[y['sub'].isin(['a','b','c','PT','DTL'])].to_string(index=False));print(y.gp.sum())
print('C-E equal vs GPX3')
t=pd.read_csv('All_genes.csv');t=t[(t.level=='cohort')&(t.metric=='Peripheral')&(t.cells>=100)]
for group in ['PT','All']:
 a=t[t.scope==group].pivot(index='gene',columns='cohort',values='mean')
 print(group,len(a[['C','E']].dropna()),a[(a.C>a.loc['GPX3','C'])&(a.E>a.loc['GPX3','E'])].index.tolist())
 print('all3',len(a.dropna()),a[(a>a.loc['GPX3']).all(axis=1)].index.tolist())
print('raw')
print(pd.read_csv('input.csv').raw.sum())
