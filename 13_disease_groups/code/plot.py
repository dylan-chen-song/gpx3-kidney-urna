import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt,ticker
import numpy as np,pandas as pd
from pathlib import Path
D=Path('figures');D.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.left':False,'axes.edgecolor':'#bccad0','axes.labelcolor':'#2c4553','text.color':'#172e3d','xtick.color':'#364d5c','ytick.color':'#475c6c'})
s=pd.read_csv('results/samples.csv');s=s[s.group!='No_ID']
metrics=['CPM','Other_pct','excess_pp']
titles=['GPX3 abundance (CPM)','Extracellular GPX3 (%)','Local excess (pp)']
colors=['#697a8b','#087f83','#7352a2','#c45c34','#a57d11']
def style(ax,j):
 ax.grid(axis='y',lw=.55,color='#dee6ea');ax.tick_params(length=0,pad=6,labelsize=9);ax.set_axisbelow(True);ax.yaxis.set_major_locator(ticker.MaxNLocator(nbins=5))
 ax.yaxis.set_major_formatter(ticker.StrMethodFormatter('{x:,.0f}') if j==0 else ticker.FuncFormatter(lambda x,_:f'{x:g}'))
def output(fig,name):
 for ext in ('png','pdf','svg'):fig.savefig(D/(name+'.'+ext),dpi=300,facecolor='white')
 plt.close(fig)
fig,axs=plt.subplots(4,3,figsize=(14,13.5));fig.subplots_adjust(left=.08,right=.98,bottom=.084,top=.892,hspace=.84,wspace=.26)
fig.text(.045,.957,'GPX3 across kidney disease groups',fontsize=22,weight='bold')
fig.text(.045,.93,'Each point represents one patient sample or tissue patch. Horizontal bars show unweighted means. Read each study on its own scale.',fontsize=11,color='#4b6373')
for j in range(3):fig.text((axs[0,j].get_position().x0+axs[0,j].get_position().x1)/2,.894,titles[j],fontsize=13,ha='center',weight='bold')
panels=[('Calgary','diagnosis',['Control','DKD_I','DKD_II','DKD_III','DKD_IV'],['Control','DKD I','DKD II','DKD III','DKD IV'],'17 biopsies'),('Hamburg','group',['Control','ANCA','LN','anti-GBM'],['Control','ANCA','Lupus','Anti-GBM'],'63 patient IDs'),('Edinburgh','group',['MCD','IgAN','Pyelo'],['MCD','IgAN','Pyelo.'],'9 biopsies and 4 nephrectomies'),('Washington','group',['Uninvolved_like','RCC_like'],['Uninvolved-like','RCC-like'],'5 inferred tissue patches')]
fig.subplots_adjust(top=.847)
for i,(st,k,groups,labels,subtitle) in enumerate(panels):
 pos=axs[i,0].get_position()
 fig.text(.045,pos.y1+.014,'ABCD'[i]+'    '+st+'   /   '+subtitle,fontsize=11,weight='bold',color='#255867')
 for j,m in enumerate(metrics):
  ax=axs[i,j];style(ax,j);xs=[]
  for l,(gr,name) in enumerate(zip(groups,labels)):
   x=s[(s.study==st)&(s[k]==gr)][m].to_numpy();xs.append(name+'\n'+f'n = {len(x)}')
   jitter=np.random.default_rng(300+i*10+l).uniform(-.18,.18,len(x)) if len(x)>1 else np.zeros(1)
   ax.scatter(l+jitter,x,s=30,alpha=.82,color=colors[l],edgecolors='white',linewidth=.45,zorder=3)
   ax.hlines(x.mean(),l-.25,l+.25,color='#142b39',lw=2.15,zorder=4)
  ax.set_xlim(-.52,len(groups)-.48);ax.set_xticks(range(len(groups)),xs);ax.tick_params(axis='x',labelsize=8.5)
  lo,hi=ax.get_ylim();ax.set_ylim(min(0,lo),hi*1.06)
  if lo<0:ax.axhline(0,color='#718894',lw=.7,ls=':')
fig.text(.045,.024,'CPM = GPX3 counts per million biological panel counts.  pp = percentage points.  Washington labels are inferred from tissue geometry and cell annotations.',fontsize=9.3,color='#4b6373')
output(fig,'GPX3_groups')
fig,axs=plt.subplots(2,3,figsize=(13.6,7.8));fig.subplots_adjust(left=.075,right=.979,top=.775,bottom=.139,hspace=.71,wspace=.28)
fig.text(.042,.93,'GPX3 contrasts within the same slide',fontsize=21,weight='bold')
fig.text(.042,.88,'Each line links two group means from one slide. Thick black lines show the average across shared slides.',fontsize=11,color='#4b6373')
t=pd.read_csv('results/within_slide_exact_tests.csv')
for i,(st,case,desc) in enumerate([('Calgary','DKD','Calgary   /   3 controls and 9 DKD biopsies'),('Hamburg','GN','Hamburg   /   6 controls and 25 glomerulonephritis samples')]):
 a=s[s.study==st];a=a.groupby(['pkg','broad'])[metrics].mean().unstack().dropna()
 fig.text(.042,axs[i,0].get_position().y1+.047,desc,weight='bold',fontsize=12,color='#255867')
 for j,m in enumerate(metrics):
  ax=axs[i,j];style(ax,j);ax.set_title(titles[j],fontsize=11,weight='bold',pad=8)
  v=a[m][['Control',case]].to_numpy()
  for l,row in enumerate(v):ax.plot([0,1],row,'o-',lw=1.4,ms=5.5,color=colors[l+1],alpha=.85)
  ax.plot([0,1],v.mean(0),'D-',lw=2.6,ms=6,color='#142c3a',zorder=4)
  ax.set_xlim(-.29,1.29);ax.set_xticks([0,1],['Control',case]);ax.set_ylim(0,ax.get_ylim()[1]*1.08)
  row=t[(t.case==case)&(t.metric==m)].iloc[0]
  ax.text(.5,-.26,f"Δ = {row.delta_same_slide:+,.0f} CPM" if not j else f"Δ = {row.delta_same_slide:+.3f} pp",transform=ax.transAxes,ha='right',fontsize=9)
  ax.text(.54,-.26,f"BH q = {row.BH_q:.4f}",transform=ax.transAxes,ha='left',fontsize=9,weight='bold' if row.BH_q<.05 else 'normal')
fig.text(.042,.028,'Only slides with both groups contribute. Exact two-sided permutations within each slide, with BH correction across six comparisons. GN = glomerulonephritis.',fontsize=9.3,color='#4b6373')
output(fig,'GPX3_within_slides')
