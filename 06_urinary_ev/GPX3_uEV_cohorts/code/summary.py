import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import false_discovery_control
P=Path(__file__).resolve().parents[1];R=P/'results';I=P/'inputs';W=P/'intermediate'
def save(x,name):x.to_csv(R/(name+'.csv'),index=False,float_format='%.12g')
def sel(n):return list(pd.read_csv(I/f'genes_{n}.csv').query('selected==1').gene)
c9=sel(9);c127=sel(127);assert len(c127)==127 and len(c9)==9 and set(c9)<=set(c127)
data=dict(Dwivedi=('T1D_macro','T1D_normo',17,37,'S11_published'),Zhao=('T2DN','T2DM',12,12,'limma'),Zhu=('DN','DM',7,13,'edgeR_QL'),Storage=('T1D_macro','T1D_normo',6,12,'edgeR_QL'),UC=('T1D_macro','healthy',5,5,'edgeR_QL'),ZhuHC=('DN','healthy',7,13,'edgeR_QL'))
main=list(data)[:3]
allres=[];summary=[]
for i,(k,(a,b,n,m,model)) in enumerate(data.items()):
 u=pd.read_csv(R/(k+'.csv'));assert u.gene.is_unique and u.p.notna().all() and np.allclose(u.BH,false_discovery_control(u.p))
 u['study']=k;u['case']=a;u['control']=b;u['model']=model;u['n_case']=n;u['n_control']=m;u['role']='main' if i<3 else 'supplement'
 u['FC']=2.**u.log2FC;u['rank_by_p']=u.p.rank(method='min').astype(int);u['BH_05']=u.BH.lt(.05)
 for nset,genes in [(9,c9),(127,c127)]:u['in'+str(nset)]=u.gene.isin(genes)
 if k=='Dwivedi':
  hits=u[u.Bonferroni<.05].sort_values('p');assert len(hits)==13 and hits.gene.iloc[2]=='GPX3';top13=hits.gene.tolist()
 if k!='Dwivedi':
  mta=pd.read_csv(W/('Zhao_meta.csv' if k=='Zhao' else k+'_QC.csv'));assert len(mta)==n+m
 u['in_paper13']=u.gene.isin(top13)
 allres.append(u);sig=u.BH_05
 summary.append([k,a,b,n,m,len(u),u.in9.sum(),u.in127.sum(),sig.sum(),(sig & (u.log2FC>0)).sum(),(sig & (u.log2FC<0)).sum(),','.join(u.gene[sig&u.in9]),','.join(u.gene[sig&u.in127])])
s=pd.DataFrame(summary,columns='study case ctrl n_case n_ctrl tested tested9 tested127 BH05 up down sig9 sig127'.split());save(s,'Summary');print(s.to_string(index=False))
u=pd.concat(allres,ignore_index=True);cols='gene study role case control n_case n_control model log2FC FC p BH Bonferroni rank_by_p in9 in127 in_paper13'.split();save(u[cols],'All_EV_long');save(u.loc[u.gene=='GPX3',cols],'GPX3')
x=u.pivot(index='gene',columns='study',values='log2FC')[main];q=u.pivot(index='gene',columns='study',values='BH')[main]
t=pd.DataFrame(index=x.index.union(c127));t.index.name='gene';t['in9']=t.index.isin(c9);t['in127']=t.index.isin(c127);t['in_paper13']=t.index.isin(top13)
for key in main:
 for col in ['log2FC','FC','p','BH']:t[key+'_'+col]=u[u.study==key].set_index('gene')[col]
t['n_tested']=x.notna().sum(axis=1).reindex(t.index,fill_value=0)
t['n_BH05']=q.lt(.05).sum(axis=1).reindex(t.index,fill_value=0)
t['median_log2FC_3']=x.median(axis=1,skipna=False)
t['direction_3']='incomplete'
t.loc[t.n_tested==3,'direction_3']='mixed_or_zero'
for lab,df in [('up',x.gt(0)),('down',x.lt(0))]:t.loc[df.index[df.all(axis=1)],'direction_3']=lab
t=t.reset_index()
for name,g in [('EV_for_later_comparison',t),('Common_3',t[t.n_tested==3]),('Candidates_127',t.set_index('gene').loc[c127].reset_index()),('Strict_9',t.set_index('gene').loc[c9].reset_index()),('Paper_13',t.set_index('gene').loc[top13].reset_index())]:
 print(name,g.direction_3.value_counts().to_dict());save(g,name)
a=t[t.direction_3.isin(['up','down']) & (t.n_BH05>=2)];save(a,'Exploratory_same_direction_BH_in_at_least_2');print(a.gene.tolist())
# The reported amount includes non-mRNA. Only extract the five storage strata.
f=pd.read_excel(I/'RNA_yield.xlsx',header=None)
out=[]
for j in range(1,6):
 vals=[f.iloc[14,j]]
 for i in [15,17]:
  vals+=[int(f.iloc[i,j].split('=')[1]),float(f.iloc[i+1,j].split('±')[0]),f.iloc[i+1,j]]
 out.append(vals)
a=pd.DataFrame(out,columns=['storage','n_noAlb','mean_noAlb_pg_ml','reported_noAlb','n_Alb','mean_Alb_pg_ml','reported_Alb'])
a['descriptive_ratio']=a.mean_Alb_pg_ml/a.mean_noAlb_pg_ml;save(a,'Total_RNA_not_mRNA');print(a.to_string(index=False))
