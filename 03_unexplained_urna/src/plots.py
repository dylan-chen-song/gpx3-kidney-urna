import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aac0c6','text.color':'#163447','xtick.color':'#385466','ytick.color':'#385466','axes.labelcolor':'#203c4e','axes.axisbelow':True,'svg.fonttype':'none','svg.hashsalt':'gpx3-rank'})
studies=['Calgary','Edinburgh','Washington','Hamburg']
def save(fig,key):
 for ext in ['png','svg']:fig.savefig(f'figures/{key}.'+ext,bbox_inches='tight',dpi=210,pad_inches=.2,metadata={'Date':None} if ext=='svg' else None)
 plt.close(fig)
z=pd.read_csv('results/top10.csv')
f,axes=plt.subplots(2,2,figsize=(11.8,8.3));f.subplots_adjust(hspace=.48,wspace=.33)
for ax,st,l in zip(axes.flat,studies,'ABCD'):
 d=z[z.cohort==st].nsmallest(7,'one_after_pp_rank');x=d.one_after_pp.values;y=np.arange(len(x));focus=d.gene=='GPX3'
 ax.barh(y,x,color=np.where(focus,'#007d75','#abbdcb'),height=.64)
 ax.set_yticks(y,[f"{i+1}  {gene}" for i,gene in enumerate(d.gene)]);ax.invert_yaxis()
 for i,v in enumerate(x):
  ax.text(v+x.max()*.018,i,f'{v:.3f}',va='center',fontsize=9,color='#006d62' if focus.iat[i] else '#355368',weight='bold' if focus.iat[i] else 'normal')
 ax.set_xlim(0,x.max()*1.21);ax.text(-.24,1.06,l,weight='bold',fontsize=14,transform=ax.transAxes)
 ax.text(0,1.06,st,transform=ax.transAxes,weight='bold',fontsize=11);ax.set_xlabel('Local excess (pp)');ax.grid(axis='x',color='#e4ebee',lw=.7);ax.tick_params(axis='y',length=0)
save(f,'Rank')
v=pd.read_csv('figures/GPX3_CDF.csv',dtype={'unit':str});f,axes=plt.subplots(2,2,figsize=(10,8.4));f.subplots_adjust(hspace=.46,wspace=.3)
for ax,st,l in zip(axes.flat,studies,'ABCD'):
 d=v[v.pkg.str[0]==st[0]]
 if st=='Calgary':d=d[d.unit.str.startswith('Slide')]
 for u,q in d.groupby('unit',sort=False):
  ax.plot(q.fit,q.probability,lw=1.5,color='#06796e',alpha=.82)
 ax.plot([0,1],[0,1],ls='--',color='#b14f30',lw=1.25);ax.text(-.15,1.06,l,transform=ax.transAxes,fontsize=14,weight='bold')
 ax.text(0,1.06,st,transform=ax.transAxes,weight='bold',fontsize=11);ax.set(xlim=(0,1),ylim=(0,1),xlabel='Fitted Rayleigh CDF',ylabel='Empirical CDF');ax.grid(color='#e2e9ec',lw=.6)
save(f,'Diffusion')
