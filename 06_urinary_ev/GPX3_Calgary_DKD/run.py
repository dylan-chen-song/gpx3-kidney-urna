from pathlib import Path
from itertools import combinations,product
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import StrMethodFormatter
root=Path(__file__).resolve().parent
R=root/'results';I=root/'inputs';F=root/'figures'
R.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
def write(v,name):v.to_csv(R/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.12g')
b=pd.read_parquet(I/'blocks.parquet')
l=pd.read_csv(I/'Calgary_FOV_labels.csv')
assert set(b.study)=={'Calgary'} and len(l)==249 and l.GSM.nunique()==17 and not l.duplicated(['pkg','fov']).any()
assert set(zip(b.pkg,b.fov,b['sample']))==set(zip(l.pkg,l.fov,l['sample']))
a=b.merge(l,on=['pkg','fov','sample'],validate='m:1')
a['group']=np.where(a.diagnosis=='Control','Control','DKD')
assert (a.g_n==a.matched).all() and (a.g_pass==a.g_O).all() and (a.g_pass==a.observed).all()
assert np.allclose(a.expected,(a.g_n*a.bg_pass/(a.bio_n-a.g_n)).fillna(0))
s=a.groupby(['pkg','GSM','sample','group','diagnosis'],as_index=False)[['g_n','bio_n','g_o','g_C','g_U','g_pass','observed','expected']].sum()
assert (s.g_C+s.g_U+s.g_pass==s.g_o).all() and s.g_n.sum()==486184
s['CPM']=1e6*s.g_n/s.bio_n
s['Other_pct']=100*s.g_pass/s.g_n
s['excess_pp']=100*(s.observed-s.expected)/s.g_n
s['shared_slide']=s.groupby('pkg').group.transform('nunique')==2
assert len(s)==17 and (s.group=='Control').sum()==3 and s.shared_slide.sum()==12
write(s,'biopsies')
M=['CPM','Other_pct','excess_pp']
def dif(y,idx):
 m=np.zeros(len(y),dtype=bool);m[list(idx)]=True
 return y[~m].mean(0)-y[m].mean(0)
def summarise(df,mode):
 grouped=[df] if mode=='all_unstratified' else [v for _,v in df.groupby('pkg')]
 possibilities=[];ctrl=[];cases=[]
 for t in grouped:
  y=t[M].to_numpy();c=(t.group=='Control').to_numpy();ctrl.append(y[c].mean(0));cases.append(y[~c].mean(0))
  possibilities.append([dif(y,z) for z in combinations(range(len(y)),c.sum())])
 obs=np.mean(cases,0)-np.mean(ctrl,0)
 null=np.mean(np.array(list(product(*possibilities))),axis=1)
 hits=(np.abs(null)>=np.abs(obs)-1e-9).sum(0);p=hits/len(null)
 write(pd.DataFrame(null,columns=M),'null_'+mode)
 return pd.DataFrame(dict(comparison=mode,metric=M,controls=(df.group=='Control').sum(),DKD=(df.group=='DKD').sum(),mean_control=np.mean(ctrl,0),mean_DKD=np.mean(cases,0),delta_DKD_minus_control=obs,permutations=len(null),extreme=hits,P_two_sided=p,BH_q_3=false_discovery_control(p)))
same=s[s.shared_slide];r=pd.concat([summarise(s,'all_unstratified'),summarise(same,'within_slide')],ignore_index=True)
write(r,'comparison');print(r.to_string(index=False))
w=s.groupby(['pkg','group'],as_index=False)[M].mean()
w['n']=s.groupby(['pkg','group']).size().values;write(w,'slide_means')
fig,ax=plt.subplots(1,3,figsize=(12,4.6));fig.subplots_adjust(left=.075,bottom=.235,right=.985,top=.735,wspace=.34)
plt.rcParams['pdf.fonttype']=42
fig.text(.038,.90,'GPX3 mRNA in diabetic kidney disease',fontsize=18,color='#112e40',weight='bold')
fig.text(.038,.825,'Calgary  /  17 biopsies, 249 fields of view     •     One point per biopsy     •     Horizontal bars show group means',fontsize=10.5,color='#405d68')
for i,(a,k,title) in enumerate(zip(ax,M,['Panel abundance (CPM)','Extracellular fraction (%)','Local excess (pp)'])):
 for j,g in enumerate(['Control','DKD']):
  t=s[s.group==g];y=t[k].values;off=np.random.default_rng(402).permutation(np.linspace(-.16,.16,len(t)))
  for z,shared in enumerate(t.shared_slide):
   col=['#197b81','#b45132'][j];a.scatter(j+off[z],y[z],s=42,edgecolor=col,linewidth=1.35,facecolor=col if shared else 'white',zorder=3)
  a.hlines(y.mean(),j-.24,j+.24,color='#15364b',lw=2.2,zorder=4)
  a.text(j,y.max()+max(s[k])*.08,(f'{y.mean():,.0f}' if not i else f'{y.mean():.2f}'),ha='center',color=col,weight='bold',fontsize=10)
 a.set_title(title,fontsize=11.5,color='#15364b',weight='bold',pad=9);a.set_xticks([0,1],['Control (3)','DKD (14)'])
 a.set_xlim(-.52,1.52);a.set_ylim(0,max(s[k])*1.22);a.grid(axis='y',color='#d9e5e8',lw=.6)
 a.spines[['top','right','left']].set_visible(False);a.spines['bottom'].set_color('#9db5bf');a.tick_params(length=0,pad=6,labelsize=9,colors='#365565')
 if i==0:a.yaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
fig.text(.038,.07,'Open circles indicate the five DKD biopsies on slide 4, which has no controls. The within-slide analysis uses the 12 filled points.',fontsize=10,color='#405d68')
for ext in ['png','pdf']:fig.savefig(F/('GPX3_control_DKD.'+ext),dpi=320)
