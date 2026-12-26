"""Offline replay of all patient and tissue level results from frozen block counts."""
import pandas as pd,numpy as np,itertools as it
from scipy.stats import rankdata
from pathlib import Path
I=Path('inputs');R=Path('results');R.mkdir(exist_ok=True)
def save(x,f):x.to_csv(R/(f+'.csv'),index=False,float_format='%.10g',encoding='utf-8-sig')
b=pd.read_parquet(I/'blocks.parquet')
w=pd.read_csv(I/'Washington_positions.csv')
w['fraction_b_c']=w.bc/w.cells
z=w.groupby('component')[['bc','cells']].sum()
tumor=(z.bc/z.cells).idxmax();assert z.loc[tumor,'bc']/z.bc.sum()>.90
w['tissue']=np.where(w.component==tumor,'RCC_like','Uninvolved_like')
w['sample']='patch_'+w.component.astype(str)
sel=b.study=='Washington'
b.loc[sel,'sample']=b.loc[sel,'fov'].map(w.set_index('fov')['sample'])
e=pd.read_csv(I/'Edinburgh_FOV_labels.csv').rename(columns={'Specimen_ID':'sample'})
c=pd.read_csv(I/'Calgary_FOV_labels.csv')
h=pd.read_csv(I/'Hamburg.csv')
labels=pd.concat([c[['sample','diagnosis','GSM','fovAnnotation']],e[['sample','diagnosis','GSM','eGFR','Fibrosis_percentage']],h[['sample','diagnosis']],w[['sample','tissue']].rename(columns={'tissue':'diagnosis'})]).drop_duplicates()
assert labels['sample'].is_unique
def summary(b,keys):
 t=b.groupby(keys)[['bio_n','g_n','g_o','g_C','g_O','g_U','g_pass','matched','observed','expected']].sum().reset_index()
 assert (t.g_o==t.g_C+t.g_O+t.g_U).all() and (t.g_O==t.g_pass).all()
 t['CPM']=1e6*t.g_n/t.bio_n
 t['Other_pct']=100*t.g_pass/t.g_n
 t['excess_pp']=100*(t.observed-t.expected)/t.g_n
 t['matched_pct']=100*t.matched/t.g_n
 return t
s=summary(b,['study','pkg','slide','sample']).merge(labels,on='sample',how='left',validate='1:1')
assert set(s.loc[s.diagnosis.isna(),'sample'])=={'unlinked_H9'}
s['diagnosis']=s.diagnosis.fillna('No_ID')
s['group']=s.diagnosis.str.replace(r'DKD_.*','DKD',regex=True).replace({'Cntrl':'Control','SLE':'LN','GBM':'anti-GBM'})
s['group']=s.group.fillna('No_ID')
s['broad']=s.group.copy();s.loc[s.group.isin(['ANCA','LN','anti-GBM']),'broad']='GN'
assert len(s)==17+13+63+5+1
save(s,'samples');save(summary(b[sel],['fov','sample']).merge(w,on=['sample','fov']),'Washington_FOV')
ck=pd.read_csv(R/'checks.csv')
d=s.groupby('pkg')[['bio_n','g_n','g_o','g_O']].sum().join(ck.set_index('pkg')[['bio_n','g_n','g_o','g_O']],rsuffix='_all').reset_index()
for k in ['bio_n','g_n','g_o','g_O']:d[k+'_coverage_pct']=100*d[k]/d[k+'_all']
d.loc[d.pkg=='H9',d.columns[1:5]]=0;d.loc[d.pkg=='H9',d.columns[-4:]]=0
save(d,'coverage')
s=s[s.group!='No_ID'].copy()
metrics=['CPM','Other_pct','excess_pp']
rows=[]
for k in ['broad','group','diagnosis']:
 for (study,cl),a in s.groupby(['study',k]):
  if k=='broad' and study!='Hamburg':continue
  if k=='diagnosis' and study!='Calgary':continue
  row=dict(study=study,grouping=k,group=cl,n=len(a),slides=a.pkg.nunique(),GPX3_counts=a.g_n.sum(),panel_counts=a.bio_n.sum())
  for met in metrics:
   v=a[met];row.update({met:v.mean(),met+'_median':v.median(),met+'_sd':v.std(),met+'_min':v.min(),met+'_max':v.max()})
  rows.append(row)
g=pd.DataFrame(rows);save(g,'groups');print(g[['study','grouping','group','n']+metrics].round(4).to_string(index=False))
# Exact labels within slide only. Test the pooled contrast on slides with both groups.
# All comparisons and endpoints share the same three measurements. No FOV as replicate.
tests=[];same=[];des=[]
for study,ref,arms in [('Calgary','Control',['DKD']),('Hamburg','Control',['GN','ANCA','LN','anti-GBM']),('Edinburgh','MCD',['IgAN','Pyelo']),('Washington','Uninvolved_like',['RCC_like'])]:
 for case in arms:
  q=s[s.study==study]; k='broad' if case=='GN' else 'group'
  a=q[q[k].isin([ref,case])];diff=a[a[k]==case][metrics].mean()-a[a[k]==ref][metrics].mean()
  des.append(dict(study=study,ref=ref,case=case,**diff.to_dict()))
  if study=="Washington":continue
  perms=[];effects=[];total=0
  for pkg,t in a.groupby('pkg'):
   if t[k].nunique()!=2:continue
   y=t[metrics].to_numpy();m=t[k].eq(ref).to_numpy();nr=m.sum();nc=len(t)-nr
   emp=y[~m].mean(0)-y[m].mean(0);effects.append(emp)
   same.append(dict(study=study,pkg=pkg,ref=ref,case=case,n_case=nc,n_ref=nr,**dict(zip(metrics,emp))))
   lab=np.array(list(it.combinations(range(len(y)),nr)));r=y[lab].sum(1)
   perms.append((y.sum(0)-r)/nc-r/nr);total+=len(t)
  if not perms:continue
  null=np.zeros((1,3))
  for arr in perms:null=(null[:,None,:]+arr[None,:,:]).reshape(-1,3)
  obs=np.mean(effects,0);null/=len(perms)
  for l,met in enumerate(metrics):
   tests.append(dict(study=study,case=case,ref=ref,metric=met,n_shared_slides=len(perms),n_samples=total,delta_same_slide=obs[l],n_permutations=len(null),P=(abs(null[:,l])>=abs(obs[l])-1e-9).mean()))
save(pd.DataFrame(des),'descriptive_differences');save(pd.DataFrame(same),'within_slide_differences')
T=pd.DataFrame(tests)
from scipy.stats import false_discovery_control
T['family']=np.where(T.case.isin(['GN','DKD']),'primary6','subtype9')
T['BH_q']=T.groupby('family').P.transform(lambda p:false_discovery_control(p.values))
save(T,'within_slide_exact_tests');print(T.round(5).to_string(index=False))
# Edinburgh: clinical data available in biopsies only. Exact stratified rank correlation by slide.
a=s[(s.study=='Edinburgh')&s.eGFR.notna()].sort_values('pkg').reset_index(drop=True);assert len(a)==9
out=[]
for predictor in ['eGFR','Fibrosis_percentage']:
 x=rankdata(a[predictor]);y=rankdata(a[metrics].values,axis=0);raw=np.corrcoef(np.column_stack([x,y]).T)[0,1:]
 idx=[list(v.index) for _,v in a.groupby('pkg')]
 for j in idx:x[j]-=x[j].mean();y[j]-=y[j].mean(axis=0)
 den=np.linalg.norm(x)*np.linalg.norm(y,axis=0)
 rho=x@y/den
 ix=np.array([sum(t,()) for t in it.product(*[list(it.permutations(j)) for j in idx])])
 null=x[ix]@y/den
 for l,met in enumerate(metrics):
  out.append(dict(predictor=predictor,metric=met,n=9,rho_unadjusted=raw[l],rho_within_slide=rho[l],permutations=len(null),P=(abs(null[:,l])>=abs(rho[l])-1e-10).mean()))
Z=pd.DataFrame(out);Z['BH_q']=false_discovery_control(Z.P);save(Z,'Edinburgh_clinical');print(Z.round(4).to_string(index=False))
