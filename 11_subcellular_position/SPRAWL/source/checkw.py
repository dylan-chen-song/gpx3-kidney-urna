import pandas as pd,numpy as np,math
from pathlib import Path
labs=pd.read_csv('W.csv');labs=labs[labs.pt==1]
gp=Path('cache/W1/genes.txt').read_text().splitlines().index('GPX3')
rows=[]
valid=[i for i,s in enumerate(Path("cache/W1/genes.txt").read_text().splitlines()) if not s.startswith(("Negative","SystemControl"))]
for f,k in labs.groupby('fov'):
 path='W1/'+str(f)
 t=np.fromfile('cache/'+path+'.tx','d,d,i,i')
 b=np.fromfile('cache/'+path+'.poly','d,d,i,i')
 r=np.fromfile('stats/'+path+'.bin','i,i,i,i,f,f,f,f,f,f,f')
 r=r[(r['f1']==gp)&np.isin(r['f0'],k.id)]
 assert np.all(np.diff(t['f2'])>=0)
 for a in r:
  i=a['f0'];c=t[np.searchsorted(t['f2'],i):np.searchsorted(t['f2'],i,side='right')]
  u,ct=np.unique(c,return_counts=True);u=np.repeat(u,ct//2)
  u=u[np.isin(u['f3'],valid)]
  assert len(u)==a['f3']
  v=b[b['f2']==i];poly=np.c_[v['f0'],v['f1']]
  x=np.c_[u['f0'],u['f1']]
  edge=np.roll(poly,-1,axis=0)-poly
  v=x[:,None,:]-poly
  w=np.clip((edge*v).sum(axis=2)/np.maximum(1.e-15,(edge*edge).sum(axis=1)),0,1)
  dist=np.sqrt(((v-w[:,:,None]*edge)**2).sum(axis=2).min(axis=1))
  s=np.sort(dist)
  med=np.median((dist.argsort().argsort()+1)[u['f3']==gp])
  y=dist[u['f3']==gp];q=np.median((s.searchsorted(y,'left')+s.searchsorted(y,'right')+1)/2)
  n=len(s);rows.append([f,i,a['f4'],(n+1-2*med)/(n-1),(n+1-2*q)/(n-1)])
z=pd.DataFrame(rows,columns='fov id main numpy midrank'.split()); print(len(z),z.mean(),(z.midrank-z.main).abs().max())
z.to_csv('W1_PT_ties.csv',index=False)
