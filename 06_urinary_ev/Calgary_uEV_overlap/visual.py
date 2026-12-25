import pandas as pd, numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,colors
from pathlib import Path
D=Path(__file__).resolve().parent
a=pd.read_csv(D/'results/candidates_127.csv')
ev=['Dwivedi','Zhao','Zhu']
assert len(a)==127 and a.symbol.is_unique and 'GPX3' in set(a.symbol)
x=a[a.direction_3=='up'].copy()
assert len(x)==19 and x.EV_complete.all()
x['tissue_pattern']=np.select([x.pass_full<4,x.ex_CPM_log2FC<0],['incomplete_gate','lower'],default='higher')
x['tissue_FC']=(2**x.ex_CPM_log2FC).where(x.pass_full==4)
x['tissue_shared_FC']=(2**x.shared_ex_CPM_log2FC).where(x.pass_full==4)
x['tissue_total_FC']=2**x.CPM_log2FC
x=x.sort_values(['tissue_pattern','tissue_FC','gene'])
x[['gene','set9','full_pp','pass_full','tissue_pattern','tissue_total_FC','tissue_FC','tissue_shared_FC','extra_pct_delta_pp']+[s+'_'+v for s in ev for v in ['FC','BH']]].to_csv(D/'results/EV_up_all_three_19.csv',index=False,encoding='utf-8-sig')
strict=a[a.set9==1].sort_values(['n_tested','direction_3','gene'],ascending=[False,False,True])
assert len(strict)==9 and strict.pass_full.eq(4).all()
strict=strict.set_index('gene').loc[['GPX3','IGFBP5','MGP','ITGB8','VIM','SOD2','TAGLN','CSF1R','C1QC']].reset_index()
more=x[(x.set9==0)&(x.pass_full==4)].sort_values('ex_CPM_log2FC')
partial=x[x.pass_full<4]
fig,ax=plt.subplots(figsize=(11.6,12.4));fig.subplots_adjust(left=.04,right=.97,top=.97,bottom=.03)
ax.set_xlim(-2.1,6.1);ax.set_ylim(29.9,-4.4);ax.axis('off')
plt.rcParams['pdf.fonttype']=42
ink='#15344a'
cm=colors.LinearSegmentedColormap.from_list('div',['#236391','#adcfdf','#f6f7f6','#f3c09e','#b2441c'])
ax.text(-2,-3.55,'Kidney and urinary EV mRNA in diabetes',fontsize=19,weight='bold',color=ink)
ax.text(-2,-2.62,'Fold changes for the nine strict candidates and other candidates higher in all three urinary EV cohorts',fontsize=11,color='#49687b')
for x0,x1,c,title in [(0,3,'#24536b','Calgary kidney tissue'),(3.06,6.06,'#176455','Urinary extracellular vesicles')]:
 ax.add_patch(plt.Rectangle((x0,-2.02),x1-x0,.92,fc=c))
 ax.text((x0+x1)/2,-1.56,title,ha='center',va='center',color='white',fontsize=11,weight='bold')
for j,title in enumerate(['Total','Intracellular','Extracellular']+ev):
 ax.text(j+.5+.06*(j>=3),-.55,title,ha='center',va='center',fontsize=10,weight='bold',color=ink)
def draw(t,y,title):
 ax.add_patch(plt.Rectangle((-2,y),8.06,.88,fc='#e8eef1'))
 ax.text(-1.9,y+.46,title,va='center',fontsize=10.5,weight='bold',color=ink)
 for i,r in enumerate(t.itertuples()):
  yy=y+1+i
  ax.text(-1.88,yy+.43,r.gene,va='center',fontsize=10.8,weight='bold',color=ink)
  for j,k in enumerate(['CPM_log2FC','inside_CPM_log2FC','ex_CPM_log2FC']+[e+'_log2FC' for e in ev]):
   v=getattr(r,k);x=j+.06*(j>=3)
   missing=pd.isna(v) or (j==2 and r.pass_full<4)
   sig=j>=3 and getattr(r,ev[j-3]+'_BH')<.05
   label=('N/A' if j==2 else '—') if missing else (('%.3f' if 0<abs(v)<.007 else '%.2f')%(2**v))+'×'+(' *' if sig else '')
   ax.add_patch(plt.Rectangle((x,yy),.99,.90,fc='#eef1f3' if missing else cm(np.clip(.5+v/4,0,1))))
   ax.text(x+.49,yy+.45,label,ha='center',va='center',weight='bold' if sig else 'normal',fontsize=10.3,color=('#71818a' if missing else ('white' if abs(v)>1.55 else ink)))
draw(strict,0,'A   All nine strict candidates')
draw(more,10.18,'B   Other candidates higher in all three EV cohorts, with all four Calgary slides passing')
draw(partial,23.36,'C   Other candidates higher in all three EV cohorts, with incomplete Calgary filtering coverage')
for y,txt in [(28.04,'Blue = lower, orange = higher.  * Transcriptome-wide BH q < 0.05 in that EV cohort.  — Untested.  N/A Fewer than four slides passed.'),(28.74,'Calgary compares DKD with non-DKD controls. Dwivedi compares macro- with normoalbuminuria in type 1 diabetes.'),(29.44,'Zhao and Zhu compare diabetic nephropathy with diabetes. Relative abundances from different people do not measure RNA flux.')]:
 ax.text(-2,y,txt,fontsize=9,color='#476172')
for ext in ['png','pdf']:fig.savefig(D/('figures/tissue_EV.'+ext),dpi=240)
