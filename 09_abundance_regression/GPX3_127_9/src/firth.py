"""Firth bias-reduced logistic regression. Joint information penalty retained when profiling."""
import numpy as np
from scipy.special import expit
from scipy.stats import chi2
from scipy.optimize import minimize,brentq
def fit(frame,y,variables,profile=None):
 data=frame[[y]+variables].dropna()
 Y=data[y].to_numpy(float);X=np.column_stack([np.ones(len(data)),data[variables].to_numpy(float)])
 n,k=X.shape;assert np.linalg.matrix_rank(X)==k and Y.max()==1 and Y.min()==0
 def evaluate(beta):
  eta=X@beta;mu=expit(eta);w=mu*expit(-eta);info=X.T@(w[:,None]*X)
  sign,ld=np.linalg.slogdet(info);assert sign>0
  inv=np.linalg.inv(info);h=w*np.sum((X@inv)*X,axis=1)
  return -np.sum(np.logaddexp(0,(1-2*Y)*eta))+.5*ld, X.T@(Y-mu+h*(.5-mu)),inv
 def optimize(start,fix=None,val=None):
  b=start.copy();free=np.arange(k)
  if fix is not None:b[fix]=val;free=np.delete(free,fix)
  def fun(z):
   b[free]=z;ll,sc,_=evaluate(b);return -ll,-sc[free]
  r=minimize(fun,b[free],method='BFGS',jac=True,options={'gtol':1e-7,'maxiter':400})
  b[free]=r.x;ll,score,inv=evaluate(b)
  assert np.max(abs(score[free]))<1e-4,(score,fix,variables,r.message)
  return b.copy(),ll,inv
 start=np.zeros(k);start[0]=np.log((Y.sum()+.5)/(n-Y.sum()+.5))
 beta,ll,inv=optimize(start)
 ans=[]
 for i,x in enumerate(variables,1):
  if profile is not None and x not in profile:continue
  se=np.sqrt(inv[i,i])
  def loss(v):
   b0=beta+inv[:,i]*(v-beta[i])/inv[i,i]
   return 2*(ll-optimize(b0,i,v)[1])
  p=chi2.sf(max(0,loss(0)),1);threshold=chi2.ppf(.95,1)
  ci=[]
  for direction in [-1,1]:
   step=se*direction*2.2
   for _ in range(12):
    if loss(beta[i]+step)>threshold:break
    step*=1.8
   ci.append(brentq(lambda z:loss(z)-threshold,beta[i],beta[i]+step,xtol=1e-6))
  ans.append(dict(term=x,n=n,events=int(Y.sum()),logOR=beta[i],OR=np.exp(beta[i]),lo=np.exp(ci[0]),hi=np.exp(ci[1]),p=p))
 return ans
if __name__=='__main__':
 import pandas as pd
 test=pd.DataFrame({'x':[1]*7+[0]*11,'y':[1]*7+[1]*2+[0]*9})
 a=fit(test,'y',['x'])[0]
 assert abs(a['OR']-(7.5*9.5)/(.5*2.5))<.0001
 print('Separated two-by-two check OK',a)
