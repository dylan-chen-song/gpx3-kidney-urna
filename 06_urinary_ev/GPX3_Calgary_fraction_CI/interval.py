"""Conditional, equal-tailed permutation CI for a common additive shift in percentage points."""
from itertools import product
from pathlib import Path
from csv import DictReader
from statistics import mean
root=Path(__file__).resolve().parent
with open(root/'biopsies.csv',encoding='utf-8-sig') as f:
    records=[r for r in DictReader(f) if r['shared_slide']=='True']
blocks=[sorted([r for r in records if r['pkg']==k],key=lambda r:r['group']) for k in ('C1','C2','C3')]
assert all([r['group'] for r in b]==['Control','DKD','DKD','DKD'] for b in blocks)
y=[[100*int(r['g_pass'])/int(r['g_n']) for r in b] for b in blocks]
labels=list(product(range(4),repeat=3))
def contrasts(delta):
    adj=[[v-(j!=0)*delta for j,v in enumerate(block)] for block in y]
    return [mean((sum(b)-4*b[k])/3 for b,k in zip(adj,ctrl)) for ctrl in labels]
t=contrasts(0)
def tails(d):
    a=contrasts(d)
    return [sum(s*(v-a[0])>=-1e-10 for v in a)/len(a) for s in (1,-1)]
def accept(d,alpha):
    return min(tails(d))>alpha/2
# For each non-observed allocation the difference is affine in the shift.
# Enumerate all breakpoints and test the two one-sided tails at each.
t1=contrasts(1)
crossings=[(t[0]-u)/(t[0]-u-t1[0]+v) for u,v in zip(t[1:],t1[1:])]
lines=[f'DKD - non-DKD = {t[0]:.6f} pp',f'Two-sided zero-shift exact P = {sum(abs(a)>=abs(t[0])-1e-10 for a in t)/len(t):.6f}']
for level in (90,95):
    alpha=1-level/100
    inside=[d for d in crossings if accept(d,alpha)]
    lo,hi=min(inside),max(inside)
    assert not accept(lo-1e-6,alpha) and not accept(hi+1e-6,alpha)
    assert all(accept(d,alpha) for d in crossings if lo<d<hi)
    lines.append(f'{level}% equal-tail permutation CI = [{lo:.6f}, {hi:.6f}] pp')
lines+=['Exploratory. 3 slides, 1 control and 3 DKD per slide. Assumes exchangeability within slide after removing a constant additive shift. No equivalence margin prespecified.']
print(*lines,sep='\n')
(root/'results.txt').write_text('\n'.join(lines)+'\n')
