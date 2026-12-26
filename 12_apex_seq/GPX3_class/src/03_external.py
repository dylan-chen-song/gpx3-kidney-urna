import pandas as pd,numpy as np,glob
from scipy.stats import fisher_exact,false_discovery_control,mannwhitneyu
import statsmodels.formula.api as sm
d=pd.read_csv('results/01_panel.csv')
rna=pd.read_table(glob.glob("inputs/GSE*deseq*")[0]).rename(columns={'Ensembl_Gene':'ensembl','Common_Gene':'alias','ERM.18C':'ERM','ERM.18C.P':'FDR','NES.18C':'NES','OMM.18C':'OMM'})
counts=pd.read_table(glob.glob('inputs/GSE*counts*')[0]).rename(columns={'Ensembl_Gene':'ensembl'})
counts['ctrl_mean']=counts.filter(regex='-C[12]$').mean(axis=1)
assert counts.filter(regex='-C[12]$').shape[1]==18
r=rna[['ensembl','alias','ERM','FDR','NES','OMM']].merge(counts[['ensembl','ERM-T1','ERM-T2','ctrl_mean']],on='ensembl',validate='one_to_one')
r['available']=r.ERM.notna()&r.FDR.notna()
r['enriched']=np.where(r.available,((r.ERM>=.75)&(r.FDR<.05)).astype(int),np.nan)
a=d.merge(r,on='ensembl',how='left',validate='many_to_one')
a['available']=a.available.eq(True)
a['logCPM']=np.log10(a.cpm);a['logLen']=np.log2(a.length);a['logUTR']=np.log2(a.utr3+1);a['logCTRL']=np.log2(1+a.ctrl_mean)
for y in ['local_pp','other_pct']:
 a[y+'_top']=(a[y+'_rank']<=np.ceil(a.groupby('study').gene.transform('size')/10)).astype(int)
a.to_csv('results/03_APEX_panel.csv',index=False)
a[a.gene.isin(['GPX3','GPX1','SELENOP','SELENOK','IGFBP5','MGP','COL9A2'])|a.local_pp_rank.le(10)].to_csv('results/03_APEX_candidates.csv',index=False)
rows=[];models=[]
for study,f in a.groupby('study'):
 b=f[f.available].copy()
 for x in ['signal','strict','other_pct_top','local_pp_top']:
  z=b.dropna(subset=[x]);pos=z[x]==1;hit=z.enriched==1
  ct=np.array([[(pos&hit).sum(),(pos&~hit).sum()],[(~pos&hit).sum(),(~pos&~hit).sum()]])
  odds,p=fisher_exact(ct)
  rows.append([study,x,len(f),len(b),len(z),int((f[x]==1).sum()),*ct.ravel(),odds,p,z[pos].ERM.median(),z[~pos].ERM.median(),mannwhitneyu(z[pos].ERM,z[~pos].ERM).pvalue])
 for y in ['other_pct','local_pp']:
  for tag,rhs in [('simple','ERM'),('adjusted','ERM+signal+logCPM+logLen+logUTR+logCTRL'),('strict','ERM+strict+logCPM+logLen+logUTR+logCTRL'),('spline','ERM+signal+bs(logCPM,df=4)+logLen+logUTR+logCTRL')]:
   m=sm.ols(y+'~'+rhs,b).fit(cov_type='HC3',use_t=True)
   models.append([study,y,tag,int(m.nobs),m.params.ERM,*m.conf_int().loc['ERM'],m.pvalues.ERM])
t=pd.DataFrame(rows,columns='study set panel available n set_total hit_in miss_in hit_out miss_out OR p median_in median_out p_MW'.split())
t['q16']=false_discovery_control(t.p);t['q16_MW']=false_discovery_control(t.p_MW);t.to_csv('results/03_enrichment.csv',index=False)
m=pd.DataFrame(models,columns='study outcome model n coef lo hi p'.split());m['q8']=m.groupby('model').p.transform(lambda z:false_discovery_control(z.values));m.to_csv('results/03_adjusted.csv',index=False)
print(t[['study','set','available','hit_in','miss_in','hit_out','miss_out','OR','q16']].round(4).to_string(index=False));print(m.query("model=='adjusted'").round(5).to_string(index=False))
print(a[a.gene.isin(['GPX3','IGFBP5','SELENOP','SELENOK','MGP'])].drop_duplicates('gene')[['gene','alias','ERM','FDR','ERM-T1','ERM-T2','ctrl_mean']].to_string(index=False))
