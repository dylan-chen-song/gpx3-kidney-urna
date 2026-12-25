from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd,numpy as np
D=Path(__file__).resolve().parents[1]
t=pd.read_csv(D/'inputs/paired.csv').query('method=="primary" and metric=="excess_pp"').copy()
assert len(t)==30 and (t.delta<0).all() and np.allclose(t.high-t.low,t.delta)
t=t.sort_values(['study','delta']).reset_index(drop=True)
t[['study','pkg','sample','low','high','delta','low_centers','high_centers']].to_csv(D/'results/GPX3_30.csv',index=False,float_format='%.10g')
ink='#163349';grey='#496579';teal='#037e78';orange='#c24f22';pale='#e3ebed'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'pdf.fonttype':42,'svg.fonttype':'none'})
fig=plt.figure(figsize=(10.8,12.9))
fig.text(.045,.958,'GPX3 local excess fell in all 30 paired specimens',fontsize=19,weight='bold')
fig.text(.046,.928,'Within 50 µm of proximal tubule (PT) cell centers   /   Local excess in percentage points (pp)',fontsize=11,color=grey)
fig.legend([Line2D([],[],marker=m,ls='',color=c,ms=7) for c,m in [(teal,'o'),(orange,'D')]],['Reference PT','Injured PT¹'],ncol=2,loc='center left',bbox_to_anchor=(.037,.897),frameon=False)
fig.text(.61,.89,'Δ = injured − reference (pp)',color=grey,fontsize=10)
def rowset(st,top):
 g=t[t.study==st].reset_index(drop=True);n=len(g);h=n*.02185
 fig.text(.045,top+.027,st,weight='bold',fontsize=14)
 fig.text(.215,top+.027,f'{n}/{n} lower     ·     median Δ {g.delta.median():.2f} pp'.replace('-','−'),fontsize=11,weight='bold',color=teal)
 for pos,txt,col in [(.67,'Ref.',teal),(.746,'Inj.',orange),(.953,'Δ',ink)]:fig.text(pos,top+.026,txt,ha='right',weight='bold',color=col,fontsize=10)
 ax=fig.add_axes([.143,top-h,.449,h]);ax.set_xlim(0,30);ax.set_ylim(n-.5,-.5);ax.set_yticks(range(n),g['sample']);ax.set_xticks(range(0,31,5));ax.tick_params(length=0,pad=6,labelsize=9)
 for sp in ax.spines.values():sp.set_visible(False)
 ax.grid(axis='x',color=pale,lw=.7);ax.set_axisbelow(True)
 for i,u in enumerate(g.itertuples()):
  y=top-(i+.5)*h/n
  if i%2==0:
   fig.add_artist(mpl.patches.Rectangle((.036,y-h/n*.5),.93,h/n,facecolor='#f3f7f8',zorder=-1,transform=fig.transFigure))
  ax.set_facecolor('none')
  ax.plot([u.high,u.low],[i,i],color='#9cabb3',lw=1.65,solid_capstyle='round')
  ax.scatter([u.low],[i],s=40,color=teal,zorder=3,ec='white',lw=.55)
  ax.scatter([u.high],[i],s=30,color=orange,marker='D',zorder=4,ec='white',lw=.5)
  for x,v,col in [(.67,u.low,teal),(.746,u.high,orange),(.953,u.delta,ink)]:
   fig.text(x,y,f'{v:.2f}'.replace('-','−'),ha='right',va='center',color=col,fontsize=9.3,weight='bold' if x>.8 else 'normal')
  wd=.114*abs(u.delta)/19
  fig.add_artist(mpl.patches.Rectangle((.88-wd,y-.0032),wd,.0064,facecolor='#38768a',transform=fig.transFigure))
rowset('Calgary',.835);rowset('Edinburgh',.379)
fig.text(.043,.045,'¹ Edinburgh combines injured and inflammatory PT. Each row is one specimen, ordered by paired difference.',fontsize=9,color=grey)
fig.text(.043,.026,'Local excess = extracellular share minus expected local background. Differences use unrounded values.',fontsize=9,color=grey)
for x in ['pdf','png','svg']:fig.savefig(D/f'figures/GPX3_30.{x}',dpi=300,facecolor='white')
