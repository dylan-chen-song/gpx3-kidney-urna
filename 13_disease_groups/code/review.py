from pathlib import Path
import pandas as pd,numpy as np,os
from itertools import combinations,product
I=Path('inputs');R=Path('results')
s=pd.read_csv(R/'samples.csv');s=s[s.group!='No_ID']
T=pd.read_csv(R/'within_slide_exact_tests.csv')
# Check exact P values by independent enumeration over patient masks for the six main tests.
res=[]
for study,case in [('Hamburg','GN'),('Calgary','DKD')]:
 a=s[s.study==study];cols=['CPM','Other_pct','excess_pp']
 arr=[];counts=[];tr=[];ft=[];weights=[];n=0
 for slide,x in a.groupby('pkg'):
  if x.broad.nunique()!=2:continue
  m=x.broad.eq('Control');counts.append(list(combinations(range(n,n+len(x)),m.sum())))
  n+=len(x);weights.extend([1/(~m).sum()]*len(x));ft.extend([1/m.sum()]*len(x));arr.extend(x[cols].to_numpy());tr.extend(m.tolist())
 ww=np.array(weights);ff=np.array(ft)
 masks=np.zeros((np.prod(list(map(len,counts))),len(arr)),bool)
 for k,v in enumerate(product(*counts)):masks[k,list(sum(v,()))]=True
 def diff(mask):return np.where(mask,-ff,ww)@np.array(arr)/len(counts)
 null=diff(masks);obs=diff(tr)
 for j,col in enumerate(cols):
  p=(np.abs(null[:,j])>=abs(obs[j])-1e-8).mean()
  row=T[(T.case==case)&(T.metric==col)].iloc[0]
  assert abs(p-row.P)<1e-8 and np.isclose(obs[j],row.delta_same_slide)
  res.append((study,col,len(null),p))
print('Verified all six exact tests:',res)
# Raw block-level patient provenance and coverage checks.
x=pd.read_parquet(I/'blocks.parquet')
h=x[x.pkg.str.match('H[1-8]')]
assert len(h['sample'].unique())==63 and h.g_o.sum()==136063 and h.g_n.sum()==7197561
for st,n in [('Calgary',249),('Edinburgh',140),('Washington',205)]:assert len(x[x.study==st][['pkg','fov']].drop_duplicates())==n
assert len(pd.read_csv(R/'checks.csv'))==18
assert pd.read_csv(R/'Washington_FOV.csv').fov.nunique()==205
assert (pd.read_csv(I/'gates.csv.gz').query("gene=='GPX3'").keep).all()
print('Verified all input counts and GPX3 gates')
