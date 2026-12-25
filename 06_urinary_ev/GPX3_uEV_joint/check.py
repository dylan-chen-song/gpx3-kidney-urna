from pathlib import Path
from statistics import NormalDist
from math import sqrt,erfc,comb
from collections import Counter
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
g=pd.read_csv(root/'inputs/EV_for_later_comparison.csv').query('n_tested==3').set_index('gene')
s=pd.read_csv(root/'results/EV_common.csv').set_index('gene').loc[g.index]
nd=NormalDist()
z=sum(np.sign(g[c+'_log2FC'])*(-g[c+'_p'].div(2).map(nd.inv_cdf)) for c in ('Dwivedi','Zhao','Zhu'))/sqrt(3)
p=z.abs().map(lambda v: erfc(v/sqrt(2))).sort_values()
adj=(p*len(p)/np.arange(1,len(p)+1))[::-1].cummin()[::-1].clip(upper=1)
np.testing.assert_allclose(adj,s.loc[adj.index,'joint_BH'],rtol=1e-9)
assert len(adj)==10431
h=pd.read_csv(root/'results/eligible_9.csv').query('n_tested==3')
v=(2*h.filter(regex='_rank$').sum(axis=1)).astype(int)
assert len(v)==41
hist=[Counter() for _ in range(7)]
hist[0][0]=1
for x in v:
    for k in range(6,0,-1):
        for a,b in hist[k-1].items(): hist[k][a+x]+=b
target=abs(41*v[h.selected==1].sum()-6*v.sum())
total=sum(hist[6].values())
extreme=sum(b for a,b in hist[6].items() if abs(41*a-6*v.sum())>=target)
assert total==comb(41,6) and extreme==pd.read_csv(root/'results/joint_sets.csv').iloc[0].extreme
print('Independent normal quantiles and BH verified for all',len(adj),'genes. Exact permutation verified by dynamic programming:',extreme,'of',total)
