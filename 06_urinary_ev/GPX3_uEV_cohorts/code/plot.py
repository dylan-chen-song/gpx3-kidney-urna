from pathlib import Path
import pandas as pd,numpy as np,matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt,colors,patches
root=Path(__file__).resolve().parents[1];R=root/'results';F=root/'figures';ink='#142E44';muted='#426078';light='#E8EFF2';red='#AE4827';blue='#21668D'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':ink,'axes.labelcolor':ink,'xtick.color':muted,'ytick.color':muted,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#C3CFD7','pdf.fonttype':42})
def save(fig,out):
 fig.savefig(F/(out+'.png'),dpi=180);fig.savefig(F/(out+'.pdf'),metadata={'CreationDate':None});plt.close(fig)
keys=['Dwivedi','Zhao','Zhu'];names=['Dwivedi  •  iScience','Zhao  •  GSE218929','Zhu  •  PRJNA1021489'];groups=['T1D  /  Macro vs normo\n17 vs 37','T2D  /  DN vs DM\n12 vs 12','DN vs DM\n7 vs 13']
cm=colors.LinearSegmentedColormap.from_list('effect',['#22618D','#9DCAD8','#F3F6F6','#EDAF85','#AD3E20'])
fig=plt.figure(figsize=(12.5,8.75));fig.text(.055,.918,'Urinary EV mRNA across three diabetic cohorts',fontsize=22,weight='bold');fig.text(.055,.868,'Nine prespecified spatial candidates   /   Fold change in the group with greater renal involvement',fontsize=12,color=muted)
d=pd.read_csv(R/'Strict_9.csv');ax=fig.add_axes([.168,.192,.785,.538]);ax.set(xlim=(-.5,2.5),ylim=(8.5,-.5));ax.set_axis_off()
for j,k in enumerate(keys):
 ax.text(j,-1.42,names[j],ha='center',va='center',weight='bold',fontsize=12);ax.text(j,-.92,groups[j],ha='center',va='center',color=muted,fontsize=10.2)
 for i,r in d.iterrows():
  if j==0:ax.text(-.55,i,r.gene,ha='right',va='center',fontsize=12,weight='bold')
  v=r[k+'_log2FC'];q=r[k+'_BH'];bg=light;fg=muted;txt='—'
  if np.isfinite(v):
   bg=cm(np.clip((v+2)/4,0,1));fg='white' if abs(v)>1.48 else ink;txt=f'{2**v:.2f}×'+('  *' if q<.05 else '')
  ax.add_patch(patches.Rectangle((j-.495,i-.48),.99,.96,fc=bg,ec='white'));ax.text(j,i,txt,ha='center',va='center',color=fg,fontsize=12.5,weight='bold' if i==0 or q<.05 else 'normal')
ax.add_patch(patches.Rectangle((-.495,-.48),2.99,.96,fc='none',ec=ink,lw=1.5))
fig.text(.055,.135,'*  BH-adjusted P < 0.05 across all tested genes in that cohort.   —  Not tested.   Color spans 0.25× (blue) to 4× (orange).',fontsize=10.2,color=muted)
fig.text(.055,.092,'Macro / normo = macroalbuminuria / normoalbuminuria. DN = biopsy-confirmed diabetic nephropathy. DM = diabetic controls.',fontsize=10.2,color=muted)
fig.text(.055,.049,'Dwivedi uses published regression estimates. Zhao and Zhu were refit. Values reflect relative abundance, not copies per mL.',fontsize=10.2,color=muted);save(fig,'Nine')
fig,axs=plt.subplots(1,3,figsize=(14.3,6.2));fig.subplots_adjust(left=.058,bottom=.24,top=.72,right=.978,wspace=.16)
fig.text(.055,.91,'Transcriptome-wide changes in urinary EVs',fontsize=22,weight='bold')
fig.text(.055,.84,'Positive values indicate higher relative expression with more severe kidney involvement. All panels use the same axes.',color=muted,fontsize=12)
for j,(a,k) in enumerate(zip(axs,keys)):
 u=pd.read_csv(R/(k+'.csv'));hi=u.BH<.05;pos=u.log2FC>0;v=-np.log10(u.BH.clip(lower=1e-4));x=u.log2FC.clip(-5,5);i=u.index[u.gene=='GPX3'][0]
 a.axvline(0,lw=.8,c='#A3B3BB');a.axhline(-np.log10(.05),lw=.9,ls='--',color=muted)
 for g,c in [(~hi,'#9DADBB'),(hi&pos,red),(hi&~pos,blue)]:a.scatter(x[g],v[g],s=8 if c!='#9DADBB' else 4,c=c,alpha=.75 if c!='#9DADBB' else .28,edgecolors='none',rasterized=True)
 a.scatter(x[i],v[i],s=94,c='white',edgecolors=ink,lw=1.7,zorder=5);a.annotate('GPX3',(x[i],v[i]),xytext=(2.75,3.18 if j==0 else 2.63),arrowprops=dict(arrowstyle='-',color=ink,shrinkB=6),weight='bold',ha='center',fontsize=10.8,bbox=dict(fc='white',ec='none',alpha=.9,pad=1.5))
 a.set_xlim(-5.2,5.2);a.set_ylim(-.1,4.3);a.set_title(names[j],fontsize=12.5,fontweight='bold',pad=22);a.text(.5,1.025,f'{sum(hi&~pos):,} down   /   {sum(hi&pos):,} up   /   {len(u):,} tested',transform=a.transAxes,ha='center',color=muted,fontsize=10.3);a.set_xlabel('log₂ fold change');a.set_yticks(range(5));a.tick_params(length=0,pad=6)
 if j==0:a.set_ylabel('−log₁₀ BH-adjusted P')
fig.text(.055,.072,'Dashed line = 5% FDR. Points beyond ±5 log₂ fold change or above 4 on the vertical scale are shown at the boundary.',fontsize=11,color=muted);save(fig,'All_genes')
