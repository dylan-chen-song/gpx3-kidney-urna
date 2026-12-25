from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
import numpy as np,pandas as pd
D=Path(__file__).resolve().parents[1];R=D/'results'
t=pd.read_csv(R/'panel_summary.csv');g=t[t.complete].copy()
g['rank_by_drop']=g.median_delta_pp.rank(method='min').astype(int)
g.sort_values('rank_by_drop').to_csv(R/'rank_960.csv',index=False,encoding='utf-8-sig')
h=g[g.down30].sort_values('median_delta_pp');assert len(h)==7 and h.all_pass.all()
ink='#153348';grey='#496579';teal='#047770';accent='#c54b20'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':ink,'xtick.color':grey,'ytick.color':grey,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,'axes.spines.left':False})
fig=plt.figure(figsize=(12,8.9));fig.text(.053,.946,'Seven genes had lower local excess in all 30 specimens',weight='bold',size=19)
fig.text(.054,.905,'Calgary and Edinburgh   /   960 shared genes   /   50 µm around proximal tubule cell centers',color=grey,fontsize=11)
fig.text(.054,.846,'A    Number of paired decreases per gene',fontsize=13,weight='bold')
ax=fig.add_axes([.104,.595,.83,.201]);n=g.down.value_counts().reindex(range(31),fill_value=0)
ax.bar(range(31),n,color=['#98b8c3']*30+[accent],width=.81)
ax.set_xlim(-.6,30.6);ax.set_xticks(range(0,31,2));ax.set_ylabel('Genes',color=grey);ax.grid(axis='y',color='#e3ecee');ax.set_axisbelow(True);ax.tick_params(length=0,pad=4)
ax.set_ylim(0,n.max()*1.15);ax.set_xlabel('Specimens with a decrease (out of 30)',color=grey)
ax.annotate('7 genes',xy=(30,7),xytext=(30,n.max()*.65),ha='right',color=accent,weight='bold',arrowprops=dict(arrowstyle='->',color=accent,connectionstyle='arc3,rad=-0.2'))
fig.text(.054,.489,'B    Within-specimen change in local excess',fontsize=13,weight='bold')
a=pd.read_csv(R/'all30_patient_pairs.csv'); order=pd.read_csv(R/'GPX3_30.csv')['sample'].tolist()
v=a.pivot(index='gene',columns='sample',values='delta_pp').loc[h.gene,order]
assert v.size==210 and (v<0).all().all()
ax=fig.add_axes([.108,.18,.708,.245])
cm=mpl.colors.LinearSegmentedColormap.from_list('difference',['#073752','#126487','#218d99','#8acbc4','#eef6f4'])
from matplotlib.colors import FuncNorm
norm=FuncNorm((lambda x:-np.sqrt(np.maximum(0,-x)),lambda y:-y*y),vmin=-20,vmax=0)
im=ax.imshow(v,cmap=cm,norm=norm,aspect='auto')
ax.set_xticks(range(30),v.columns,rotation=60,ha='right',fontsize=8,rotation_mode='anchor')
ax.set_yticks(range(7),v.index,weight='bold');ax.get_yticklabels()[0].set_color(accent)
ax.set_xticks(np.arange(.5,29,1),minor=True);ax.set_yticks(np.arange(.5,6,1),minor=True)
ax.grid(which='minor',color='white',lw=1.1);ax.tick_params(which='both',length=0,pad=5);ax.axvline(16.5,color='white',lw=4)
for xx,label in [(8,'Calgary   ·   17'),(23,'Edinburgh   ·   13')]:ax.text(xx,-.88,label,ha='center',va='bottom',weight='bold',size=10)
for i,r in enumerate(h.itertuples()):
 ax.text(31.9,i,f'−{abs(r.median_delta_pp):.2f}',ha='center',va='center',color=accent if i==0 else ink,weight='bold')
 ax.text(35.3,i,f'{r.inj_positive}/30',ha='center',va='center')
ax.text(31.9,-.88,'Median Δ',ha='center',va='bottom',size=9.5,weight='bold')
ax.text(35.3,-.88,'Still > 0¹',ha='center',va='bottom',size=9.5,weight='bold')
cb=fig.colorbar(im,cax=fig.add_axes([.11,.061,.36,.016]),orientation='horizontal',ticks=[-20,-12,-6,-3,-1,0]);cb.outline.set_visible(False);cb.ax.tick_params(length=0,labelsize=9)
fig.text(.504,.063,'Δ = injured − reference (percentage points)',fontsize=10,color=grey)
fig.text(.504,.029,'¹ Specimens with positive local excess near injured PT.',fontsize=9,color=grey)
for x in ['pdf','png','svg']:fig.savefig(D/f'figures/panel.{x}',dpi=300,facecolor='white')
