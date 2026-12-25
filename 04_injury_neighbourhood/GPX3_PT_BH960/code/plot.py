import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import pandas as pd,numpy as np
D=Path(__file__).resolve().parents[1];s=pd.read_csv(D/'results/joint_960.csv')
ink='#183449';gray='#526c7d';teal='#087c72';orange='#c34b1c'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'svg.fonttype':'none','text.color':ink,'axes.labelcolor':ink,'xtick.color':gray,'ytick.color':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
fig=plt.figure(figsize=(10.8,7.35))
fig.text(.06,.932,'GPX3 and 93 other genes show lower local excess in both cohorts',fontsize=16.5,weight='bold')
fig.text(.06,.883,'Each dot represents one of 960 shared genes. Negative values indicate lower local excess near injured PT cells.',fontsize=10.5,color=gray)
ax=fig.add_axes([.096,.208,.618,.587])
ax.set_xlim(-9.6,5.7);ax.set_ylim(-5,4);ax.set_xticks(np.arange(-8,6,2));ax.set_yticks(range(-4,5,2))
ax.axvspan(-9.6,0,ymin=0,ymax=5/9,color='#f0f8f7')
ax.grid(color='#e1e8ed',lw=.7);ax.set_axisbelow(True);ax.tick_params(length=0,pad=5)
ax.axhline(0,color='#7f909d',lw=.95);ax.axvline(0,color='#7f909d',lw=.95)
ax.set_xlabel('Calgary   ·   median paired difference (pp)',labelpad=9,fontsize=11)
ax.set_ylabel('Edinburgh   ·   median paired difference (pp)',labelpad=9,fontsize=11)
x='Calgary_median_delta_pp';y='Edinburgh_median_delta_pp'
for mask,c,sz,opacity in [(~s.both_down,'#a6b4c0',14,.53),(s.both_down,teal,24,.88),(s.gene=='GPX3',orange,85,1)]:
 v=s[mask];ax.scatter(v[x],v[y],color=c,s=sz,alpha=opacity,lw=.42,edgecolor='white',zorder=3)
for gene,xy in [('GPX3',(-9.1,-2.48)),('MT1X',(-2.95,-4.68)),('TLR2',(-6.65,-3.38)),('COL9A2',(-8.15,-3.92)),('SERPINA1',(-6.75,-4.49))]:
 r=s[s.gene==gene].iloc[0];c=orange if gene=='GPX3' else ink
 ax.annotate(gene,xy=(r[x],r[y]),xytext=xy,color=c,fontsize=11 if gene=='GPX3' else 9,weight='bold',arrowprops={'arrowstyle':'-','color':c,'lw':.8},zorder=5)
ax.text(-9.12,3.37,'Significant decrease in both',fontsize=10,weight='bold',color=teal)
ax.text(-9.12,2.75,'94 / 960 genes  (9.8%)',fontsize=12.5,weight='bold',color=teal)
fig.text(.756,.76,'Significant decreases',fontsize=11.3,weight='bold')
for i,(k,n) in enumerate([('Calgary','184'),('Edinburgh','290'),('Both cohorts','94')]):
 fig.text(.756,.708-i*.047,k,fontsize=10.3,color=gray);fig.text(.947,.708-i*.047,n,ha='right',fontsize=11.5,color=teal,weight='bold')
fig.text(.756,.51,'GPX3  /  drop rank',fontsize=11.5,weight='bold',color=orange)
for i,(k,n) in enumerate([('Calgary','1 / 960'),('Edinburgh','8 / 960'),('All 30 paired','1 / 960')]):
 fig.text(.756,.453-i*.047,k,fontsize=10,color=gray);fig.text(.947,.453-i*.047,n,ha='right',fontsize=10.8,weight='bold')
fig.text(.756,.265,'Ranks use median change,\nnot adjusted P values.',fontsize=9.4,color=gray,linespacing=1.5)
fig.text(.06,.082,'Two-sided exact Wilcoxon signed-rank tests. BH adjustment across 960 genes separately in each cohort.',color=gray,fontsize=9.7)
fig.text(.06,.048,'Teal and orange denote an adjusted P < 0.05 and a negative paired median in each cohort. pp = percentage points.',color=gray,fontsize=9.7)
for ext in ('png','pdf','svg'):fig.savefig(D/f'figures/BH960.{ext}',dpi=300,facecolor='white')
