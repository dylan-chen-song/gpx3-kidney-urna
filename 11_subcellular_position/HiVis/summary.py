import numpy as np,pandas as pd,scipy.stats as st
from statsmodels.stats.multitest import multipletests
a=pd.read_csv('genes.csv.gz')
rng=np.random.default_rng(82937)
def bh(v):
 i=np.isfinite(v);w=np.full(len(v),np.nan)
 if i.any():w[i]=multipletests(v[i],method='fdr_bh')[1]
 return w
def bounds(x):
 x=np.asarray(x);x=x[np.isfinite(x)]
 return np.quantile(np.median(rng.choice(x,(30000,len(x))),axis=1),[.025,.975]) if len(x)>=3 else (np.nan,np.nan)
out=[]
for (c,k),d in a.groupby(['cohort','contrast']):
 s=d[d['sample']!='pooled'].copy();z=d[d['sample']=='pooled'].copy().set_index('gene')
 z['fold']=2**z.log2fc;z['rank100']=z.log2fc.where(z.count1+z.count2>=100).rank(ascending=False,method='min');z['eligible100']=z.rank100.count()
 z['q05_positive100']=((z.qval<.05)&(z.log2fc>0)&z.rank100.notna()).sum()
 if c!='W':
  for threshold in [1,20]:
   f=s[s.count1+s.count2>=threshold];w=f.pivot(index='gene',columns='sample',values='log2fc').reindex(z.index)
   n=w.count(axis=1);p=(w>0).sum(axis=1);neg=(w<0).sum(axis=1);pv=np.minimum(1,2*st.binom.cdf(np.minimum(p,neg),p+neg,.5));pv[n<3]=np.nan
   tag='' if threshold==1 else '_min20'
   for label,v in [('n',n),('positive',p),('negative',neg),('median_log2',w.median(axis=1)),('sign_p',pv),('sign_q',bh(pv))]:z[label+tag]=v
   z.loc['GPX3',['median_lo'+tag,'median_hi'+tag]]=bounds(w.loc['GPX3'])
  # Calculate each tail separately to avoid 1-p subtraction
  N=(s.total1+s.total2).values;K=(s.count1+s.count2).values;M=s.total1.values;v=s.count1.values
  # For 0/0 genes both tails are missing.
  ps=[]
  for tail in ['greater','less']:
   vv=st.hypergeom.sf(v-1,N,K,M) if tail=='greater' else st.hypergeom.cdf(v,N,K,M)
   s['minus2log']=np.where(K>0,-2*np.log(np.maximum(vv,1.e-300)),np.nan)
   t=s.groupby('gene').minus2log.agg(['sum','count']).reindex(z.index)
   ps.append(st.chi2.sf(t['sum'],2*t['count']))
  qq=bh(np.concatenate(ps)).reshape(2,-1)
  for i,tail in enumerate(['greater','less']):
   z['fisher_p_'+tail]=ps[i];z['fisher_q_'+tail]=qq[i]
 out.append(z.reset_index())
 print(c,k,'done',flush=True)
b=pd.concat(out,ignore_index=True);b.to_csv('all_genes_summary.csv',index=False)
u=b[b.gene=='GPX3'].copy()
q=pd.read_csv('conditional.csv');rows=[]
for (c,k),d in q.groupby(['cohort','contrast']):
 x=d.excess_pp.dropna();lo,hi=bounds(x)
 rows.append([c,k,d.gp_total.sum(),len(x),sum(x>0),x.median(),lo,hi,d.numerator.sum()/d.denominator.sum(),st.binomtest(sum(x>0),sum(x!=0)).pvalue if len(x)>1 else np.nan])
j=pd.DataFrame(rows,columns='cohort contrast matched_gp matched_samples matched_positive median_excess_pp median_excess_lo median_excess_hi pooled_MH_OR matched_sign_p'.split())
u=u.merge(j,how='left');u.to_csv('GPX3_HiVis.csv',index=False)
print(u[['cohort','contrast','fold','rank100','eligible100','q05_positive100','n','positive','median_log2','median_lo','median_hi','sign_q','fisher_q_greater','fisher_q_less','pooled_MH_OR']].round(5).to_string(index=False))
