import pandas as pd,numpy as np,glob
from scipy.stats import fisher_exact,false_discovery_control,mannwhitneyu
import statsmodels.formula.api as sm
d=pd.read_csv('results/01_all_genes.csv')
rna=pd.read_table(glob.glob("inputs/GSE*deseq*")[0]).rename(columns={'Ensembl_Gene':'ensembl','Common_Gene':'alias','ERM.18C':'ERM','ERM.18C.P':'FDR','NES.18C':'NES','OMM.18C':'OMM'})
counts=pd.read_table(glob.glob('inputs/GSE*counts*')[0]).rename(columns={'Ensembl_Gene':'ensembl'})
counts['ctrl_mean']=counts.filter(regex='-C[12]$').mean(axis=1)
assert counts.filter(regex='-C[12]$').shape[1]==18
r=rna[['ensembl','alias','ERM','FDR','NES','OMM']].merge(counts[['ensembl','ERM-T1','ERM-T2','ctrl_mean']],on='ensembl',validate='one_to_one')
r['available']=r.ERM.notna()&r.FDR.notna()
r['enriched']=np.where(r.available,((r.ERM>=.75)&(r.FDR<.05)).astype(int),np.nan)
# SOD2 is the only missing Ensembl ID with a unique exact symbol hit among 879 eligible genes.
r=r.rename(columns={'ensembl':'apex_id'})
d['apex_id']=d.ensembl
rescue=d.loc[d.n_studies.ge(3)&~d.ensembl.isin(r.apex_id)&d.symbol.isin(r.alias),'symbol'].tolist()
assert rescue==['SOD2'] and r.loc[r.alias.eq('SOD2'),'apex_id'].tolist()==['ENSG00000112096']
assert d.loc[d.gene.eq('SOD2'),'HGNC'].iat[0]=='HGNC:11180'
d.loc[d.gene.eq('SOD2'),'apex_id']='ENSG00000112096'
assert d.loc[d.n_studies.ge(3),'apex_id'].is_unique
a=d.merge(r,on='apex_id',how='left',validate='many_to_one')
a['available']=a.available.eq(True)
from firth import fit
from scipy.stats.contingency import odds_ratio
a['logCTRL']=np.log2(1+a.ctrl_mean)
a.to_csv('results/03_APEX_all.csv',index=False)
rows=[];adjust=[];checks=[]
for y,k in [('set127',3),('set9',4)]:
 f=a[a.n_studies>=k];v=f[f.available];case=v[v[y]==1];other=v[v[y]==0]
 f[f[y]==1].to_csv('results/03_APEX_'+y+'.csv',index=False)
 for x in [y,'signal','strict']:
  b=v.dropna(subset=[x]);g=b[b[x]==1];h=b[b[x]==0]
  ct=np.array([[g.enriched.sum(),len(g)-g.enriched.sum()],[h.enriched.sum(),len(h)-h.enriched.sum()]],int)
  orr,p=fisher_exact(ct);ci=odds_ratio(ct).confidence_interval()
  rows.append(dict(group=y,comparison=x,eligible=len(f),evaluated=len(b),total_in=int((f[x]==1).sum()),in_eval=len(g),hit_in=int(g.enriched.sum()),rest_eval=len(h),hit_rest=int(h.enriched.sum()),OR=orr,lo=ci.low,hi=ci.high,p=p,median_in=g.ERM.median(),median_rest=h.ERM.median(),p_rank=mannwhitneyu(g.ERM,h.ERM).pvalue,hits=','.join(g.loc[g.enriched.eq(1),'gene'])))
 for x in ['ERM','enriched']:
  for covar in ['signal','strict']:
   for omit in [0,1]:
    b=v if not omit else v[v.gene!='GPX3']
    terms=[x,'zCPM','logCTRL',covar]+(['four'] if y=='set127' else [])
    for q in fit(b,y,terms,[x]):adjust.append(dict(group=y,definition=covar,omit_GPX3=omit,**q))
 ct=pd.crosstab(f[y],f.available).reindex(index=[1,0],columns=[True,False],fill_value=0)
 checks.append([y,len(case),len(other),int(f[y].sum()),len(f)-int(f[y].sum()),fisher_exact(ct.values).pvalue])
t=pd.DataFrame(rows);u=pd.DataFrame(adjust);m=t.group==t.comparison
t.loc[m,'q4']=false_discovery_control(t.loc[m,['p','p_rank']].values.flatten()).reshape(2,2)[:,0]
t.loc[m,'q4_rank']=false_discovery_control(t.loc[m,['p','p_rank']].values.flatten()).reshape(2,2)[:,1]
v=(u.definition=='signal')&(u.omit_GPX3==0);u.loc[v,'q4']=false_discovery_control(u.loc[v,'p'])
t.to_csv('results/03_APEX_tests.csv',index=False);u.to_csv('results/03_APEX_adjusted.csv',index=False)
pd.DataFrame(checks,columns='group eval_case eval_other total_case total_other missingness_p'.split()).to_csv('results/03_APEX_coverage.csv',index=False)
print(t.drop(columns=['hits']).round(4).to_string(index=False))
print(u[v].round(5).to_string(index=False));print(checks)
print(a.query('set9==1')[['gene','ERM','FDR','enriched','ctrl_mean']].round(5).to_string(index=False))
print('127 hits',t.hits.iloc[0])
