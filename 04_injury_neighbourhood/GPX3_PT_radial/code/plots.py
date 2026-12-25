from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd,numpy as np
D=Path(__file__).resolve().parents[1];R=D/'results';F=D/'figures'
ink='#163145';grey='#526878';colors=['#097973','#d4752b','#873d78'];grid='#e2e9ed'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'axes.labelcolor':grey,'xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def write(fig,fn):
 for ext in ['png','pdf','svg']:fig.savefig(F/(fn+'.'+ext),dpi=300,facecolor='white')
 plt.close(fig)
def style(ax):
 ax.tick_params(length=0,pad=5);ax.grid(axis='y',color=grid,lw=.75);ax.set_axisbelow(True)
def title(fig,name,note):
 fig.text(.055,.953,name,fontsize=17,weight='bold')
 fig.text(.055,.912,note,fontsize=10,color=grey)
def legend(fig,labels):
 fig.legend([Line2D([],[],color=c,lw=2.4) for c in colors],labels,loc='center left',bbox_to_anchor=(.045,.87),ncol=3,frameon=False,columnspacing=2.5)
c=pd.read_csv(R/'curves.csv'); assert not np.isinf(c.select_dtypes('number')).any().any()
for typ in ['main','enrichment']:
 fig,axs=plt.subplots(2,2,figsize=(10.4,8.0));fig.subplots_adjust(top=.784,left=.095,bottom=.139,right=.966,wspace=.25,hspace=.42)
 if typ=='main':
  title(fig,'Extracellular GPX3 around proximal tubule cells','All annotated PT centers  /  1 µm rings  /  Equal image weights within each study')
  plots=[('extra_density','Extracellular GPX3 per 1,000 µm²',1000),('extra_pct','Extracellular fraction (%)',1)]
 else:
  title(fig,'GPX3 enrichment relative to random cells','Ratio of log₂(1 + density) to the corresponding value for 10,000 randomly sampled centers per study')
  plots=[('total_ratio','Total GPX3 enrichment',1),('extra_ratio','Extracellular GPX3 enrichment',1)]
 legend(fig,['Reference PT','Injured PT','Inflammatory PT (Edinburgh only)'])
 for i,(y,label,k) in enumerate(plots):
  for j,st in enumerate(['Calgary','Edinburgh']):
   ax=axs[i,j];style(ax);ax.set_title(chr(65+2*i+j)+'    '+st,loc='left',size=12,weight='bold',pad=9)
   for col,state in zip(colors,['PT','Injured','Inflammatory']):
    z=c[(c.study==st)&(c.state==state)]
    if len(z):ax.plot(z.um,z[y]*k,color=col,lw=1.8,marker='o',ms=2.6)
   ax.set_xlim(0,50);ax.set_ylim(bottom=0);ax.set_ylabel(label)
   if i:ax.set_xlabel('Distance from PT centroid (µm)')
   if typ!='main':ax.axhline(1,ls='--',lw=1,color=grey,zorder=0)
   if y=='extra_pct':ax.set_ylim(0,36)
   ax.axvline(5,lw=.7,ls=':',color=grey)
 foot='Cell-centered neighborhoods can overlap. The dashed vertical line marks 5 µm. Curves are descriptive.' if typ=='main' else 'Calgary extracellular ratios at 0–3 µm are undefined (zero background). Ratios near the center are sensitive to small counts.'
 fig.text(.055,.035,foot,color=grey,fontsize=9)
 write(fig,'radial_GPX3' if typ=='main' else 'radial_enrichment')
t=pd.read_csv(R/'paired.csv').query('method=="primary"')
fig,axs=plt.subplots(2,2,figsize=(11.1,9.0));fig.subplots_adjust(left=.127,right=.97,top=.824,bottom=.108,hspace=.34,wspace=.32)
title(fig,'Within-specimen changes in GPX3 distribution','Injured minus reference PT, in percentage points. Negative values indicate a decrease near injured PT.')
fig.legend([Line2D([],[],marker='o',ms=6,color=col,lw=0,markerfacecolor=fill) for col,fill in [(grey,'white'),(colors[0],colors[0]),(colors[1],colors[1])]],['64 µm grid','0–50 µm, decrease','0–50 µm, increase'],loc='center left',bbox_to_anchor=(.045,.871),ncol=3,frameon=False)
for i,st in enumerate(['Calgary','Edinburgh']):
 for j,m in enumerate(['extra_pct','excess_pp']):
  ax=axs[i,j];z=t[(t.study==st)&(t.metric==m)].sort_values('sample',key=lambda x:x.str.replace(r'(\d+)',lambda w:w.group().zfill(2),regex=True))
  ax.set_title(chr(65+i*2+j)+'    '+st+'   /   '+['Extracellular fraction','Local excess'][j],loc='left',size=11,fontweight='bold',pad=8)
  ax.set_yticks(np.arange(len(z)),z['sample'],fontsize=8.3)
  ax.axvline(0,color=grey,ls='--',lw=1)
  for r,u in enumerate(z.itertuples()):
   if r%2==0:ax.axhspan(r-.5,r+.5,color='#f4f7f8',zorder=-1)
   if np.isfinite(u.old_delta):
    ax.plot([u.old_delta,u.delta],[r,r],lw=1.2,color='#97a8b1')
    ax.scatter(u.old_delta,r,s=26,facecolor='white',edgecolor=grey,zorder=3)
   ax.scatter(u.delta,r,s=32,color=colors[0] if u.delta<0 else colors[1],zorder=4)
  ax.set_ylim(len(z)-.4,-.6);ax.set_xlim((-38,5) if j==0 else (-22,6));ax.tick_params(length=0,pad=4)
  if i:ax.set_xlabel('Paired difference (percentage points)')
fig.text(.055,.035,'A single filled dot marks a specimen without a qualifying grid comparison. In Edinburgh, injury includes inflammatory PT.',fontsize=9,color=grey)
write(fig,'grid_vs_radial')
a=pd.read_csv(R/'figure4g_verification.csv')
fig,axs=plt.subplots(2,2,figsize=(10.4,8.3));fig.subplots_adjust(top=.783,left=.083,bottom=.125,right=.958,wspace=.22,hspace=.39)
title(fig,'Figure 4g   /   Reference data check','Dots show the published values. Lines show the computation from the deposited object using the public script logic.')
legend(fig,['Healthy epithelia','Injured epithelia','Inflammatory epithelia'])
for i,(ax,panel) in enumerate(zip(axs.flat,['Inflammatory','Myofibroblast','Monocyte','cDC'])):
 style(ax);ax.set_title(chr(65+i)+'    '+panel+('    ·    sum of three genes' if i==2 else ''),fontsize=11,loc='left',weight='bold')
 for state,col in zip(['Healthy','Injured','Inflammatory'],colors):
  v=a[(a.run=='script')&(a.panel==panel)&(a.state==state)]
  ax.plot(v.um,v.published_scale_check,color=col,lw=1.3);ax.scatter(v.um,v.published,facecolors='white',edgecolors=col,s=10,lw=.8,zorder=3)
  if i==2:ax.plot(v.um,v.computed,color=col,lw=1,ls='--')
 ax.set_ylim(bottom=0);ax.set_xlim(0,51)
 if i>1:ax.set_xlabel('Distance from centroid (µm)')
 if i%2==0:ax.set_ylabel('Relative enrichment')
fig.text(.05,.034,'Panel C only: dashed lines show the script mean. Solid lines are 3 × that mean. All other panels use unmodified script values.',color=grey,fontsize=9)
write(fig,'Figure4g_check')
fig,axs=plt.subplots(1,2,figsize=(10.7,4.85));fig.subplots_adjust(left=.089,right=.965,bottom=.21,top=.68,wspace=.22)
fig.text(.055,.926,'Edinburgh   /   GPX3 in the deposited Seurat object',fontsize=16,weight='bold')
fig.text(.055,.858,'GPX3 extension of the reference code. These curves use the molecules in the object, without extracellular classification.',fontsize=9.5,color=grey)
fig.legend([Line2D([],[],color=c,lw=2.4) for c in colors],['Reference PT','Injured PT','Inflammatory PT'],loc='center left',bbox_to_anchor=(.045,.785),ncol=3,frameon=False)
ls=[]
for i,(ax,n) in enumerate(zip(axs,['script','all_50k'])):
 style(ax);ax.set_title(['A   Public script   /   first image reused','B   All seven images   /   one pass each'][i],loc='left',fontsize=11,weight='bold',pad=9)
 z=pd.read_csv(R/f'reference_genes_{n}.csv').query('gene=="GPX3"')
 for label,col in zip(['PT','PT Injured','PT Inflammatory'],colors):
  ax.plot(z.um,z[label],color=col,lw=1.9,marker='o',ms=2.6)
  ls.append([n,label,z[label].mean()])
 ax.set_ylim(0,3.2);ax.set_xlim(0,50);ax.set_xlabel('Distance from PT centroid (µm)');ax.axhline(1,ls='--',lw=.8,color=grey)
 if i==0:ax.set_ylabel('Relative enrichment')
fig.text(.055,.048,'Both analyses use the same 50,000 random center labels. Dotted baseline = 1. Results are descriptive.',fontsize=9.4,color=grey)
write(fig,'object_comparison')
pd.DataFrame(ls,columns=['method','label','mean_of_50_ratios']).to_csv(R/'object_comparison.csv',index=False)
