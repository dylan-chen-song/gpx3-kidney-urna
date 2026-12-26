from conditional import *
import itertools as it
rng=np.random.default_rng(412)
n=120
X=np.tile([0.,20.,20.,0.],n);Y=np.tile([0.,0.,20.,20.],n)
starts=np.arange(n+1,dtype='i')*4;ids=np.repeat(np.arange(n,dtype='i'),8)
x=rng.integers(1,10,len(ids)).astype('d')
y=np.full(len(x),10.)
flags=rng.integers(0,4,len(ids),dtype='i')
flags[::8]=1;flags[1::8]=0
result=np.zeros((n,2,2,9))
args=[starts,X,Y,ids,x,y,flags,result]
lib.compare(n,len(ids),0,*(z.ctypes.data for z in args))
m,o,g,on,gn,wa,wc,wn,wx=result[:,0,0,:].T
expected=conditional_null(o,g,on,gn,wx)
def prob(d,b):
 dif=d[~b][None,:]-d[b][:,None]
 return ((dif>0)+.5*(dif==0)).mean()
for k in range(n):
 z=flags[ids==k];d=x[ids==k]
 b=(z%2)==1;nc=z>=2
 assert np.isclose(prob(d,b),wa[k]/(o[k]+on[k])/(g[k]+gn[k]))
 assert np.isclose(prob(d[~nc],b[~nc]),wc[k]/(o[k]*g[k]))
 vals=[]
 for a1 in it.combinations(np.where(nc)[0],int(gn[k])):
  for a2 in it.combinations(np.where(~nc)[0],int(g[k])):
   vals.append(prob(d,np.isin(np.arange(8),a1+a2)))
 assert np.isclose(expected[k],np.mean(vals),rtol=0,atol=1e-12)
print('PASS. 120 synthetic cells. Ties, direct pair comparisons and exhaustive label permutations within each compartment.')
