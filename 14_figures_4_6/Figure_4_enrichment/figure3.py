"""Four-panel Figure 3. Replot frozen point estimates and clusterProfiler output."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import numpy as np,pandas as pd
from matplotlib import pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,AsinhNorm,Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from palette import *
root=Path(__file__).resolve().parent
out=root/'figures';out.mkdir(exist_ok=True);(root/'preview').mkdir(exist_ok=True)
tables=root/'Figure_3_tables';tables.mkdir(exist_ok=True)
data=root/'inputs'/'GPX3_127_9'/'results';go=root/'inputs'/'GPX3_GO_KEGG_two_steps'/'results'
d=pd.read_csv(data/'00_frozen.csv'); u=pd.read_csv(data/'00_unit.csv.gz')
a=pd.read_csv(go/'default_hits.csv').set_index('ID')
g=pd.read_csv(go/'membership_960.csv')
co=['Calgary','Edinburgh','Washington','Hamburg']
genes=['GPX3','IGFBP5','SOD2','MGP','C1QC','VIM','ITGB8','CSF1R','TAGLN']
assert not d.duplicated(['study','gene']).any()
assert d.groupby('gene').size().eq(4).sum()==217
assert d[d.pass_full>0].groupby('gene').size().eq(4).sum()==82
assert set(d[d.set9.eq(1)].gene)==set(genes)
assert len(g)==960 and g.all_pass.sum()==203
assert d.groupby('study').size().reindex(co).tolist()==[989,960,1000,480]
assert d.full_pp.notna().all()
assert d.loc[d.gene.eq('GPX3')].set_index('study').loc[co,'full_pp_rank'].tolist()==[1,7,26,1]
# Match the run order in Figure 1. The original filenames are not ordered by run.
unitnames=['Slide1A','Slide2A','Slide3A','Slide4A','Biopsy_1-3','Biopsy_4-6','Biopsy_7-9','Nephrectomy1-4','MTB1','0011216','0011546','0011284','0011287','0011695','0011707','0011762','0011186','0018775']
labels=['1A','2A','3A','4A','B1','B2','B3','N','W']+['H'+str(i) for i in range(1,10)]
b=u[u.gene.isin(genes)].copy()
b['figure_label']=b.unit.map(dict(zip(unitnames,labels)))
assert b.shape[0]==162 and b.figure_label.notna().all()
mat=b.pivot(index='gene',columns='unit',values='full_pp').loc[genes,unitnames]
ok=b.pivot(index='gene',columns='unit',values='pass_full').loc[genes,unitnames]
assert np.allclose(b.groupby(['gene','study']).full_pp.mean().sort_index(),d[d.gene.isin(genes)].set_index(['gene','study']).full_pp.sort_index())
assert mat.gt(0).sum(axis=1).tolist()==[18,18,18,17,16,16,16,12,11]
assert (~ok).sum().sum()==1 and not ok.loc['CSF1R','Nephrectomy1-4']
d[['study','gene','full_pp','full_pp_rank','pass_full','set9']].sort_values(['study','full_pp_rank']).to_csv(tables/'A_all_genes.csv',index=False)
b[['gene','study','pkg','unit','figure_label','full_pp','pass_full']].to_csv(tables/'B_unit_estimates.csv',index=False)
mat.rename(columns=dict(zip(unitnames,labels))).to_csv(tables/'B_heatmap_pp.csv')
# Preserve all eight GO terms from the prior manuscript. Add the cytoskeletal BP term.
spec={'BP':['GO:0006457','GO:0097435','GO:0019882'],'CC':['GO:0070062','GO:0042611','GO:0030134'],'MF':['GO:0005198','GO:0023026','GO:0003723']}
groups=[a.loc[ids].sort_values('p.adjust') for ids in spec.values()]
C=pd.concat(groups);D=a[a.category.eq('KEGG')].sort_values('p.adjust')
assert [len(C),len(D)]==[9,5] and a.groupby('category').size().to_dict()=={'BP':9,'CC':67,'MF':10,'KEGG':5}
for key,v in [('C_GO',C),('D_KEGG',D)]:
 assert v.passed_default.all() and v['p.adjust'].lt(.05).all()
 v.to_csv(tables/(key+'.csv'))
apply_matplotlib()
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.1,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.major.size':0,'ytick.major.size':0,'axes.labelpad':6,'axes.linewidth':.65,'axes.unicode_minus':True})
f=plt.figure(figsize=(12.3,13.35),facecolor='white')
def txt(x,y,s,sz=10,col=INK,bd=False,align='center',rot=0):
 return f.text(x,y,s,fontsize=sz,color=col,weight='bold' if bd else 'normal',va='center',ha=align,rotation=rot)
def panel(x,y,k):txt(x,y,k,17,INK,True,'left')
panel(.012,.976,'A')
for j,name in enumerate(co):
 z=d[d.study==name].sort_values('full_pp_rank')
 l=.076+j*.232; w=.19
 ax=f.add_axes([l,.773,w,.167]);ax.set_axisbelow(True);ax.grid(axis='y',lw=.65)
 ax.axhline(0,color='#8996A4',ls=(0,(3,2)),lw=.9)
 other=z[z.set9==0];cand=z[(z.set9==1)&(z.gene!='GPX3')];star=z[z.gene=='GPX3'].iloc[0]
 ax.scatter(other.full_pp_rank,other.full_pp,s=6.5,color=BLUE,alpha=.72,lw=0,zorder=2)
 ax.scatter(cand.full_pp_rank,cand.full_pp,s=31,marker='o',color=GOLD,edgecolor='white',lw=.5,zorder=3)
 ax.scatter(star.full_pp_rank,star.full_pp,s=61,marker='D',color=ROSE,edgecolor='white',lw=.65,zorder=5)
 ticks=[[1,500,989],[1,480,960],[1,500,1000],[1,240,480]][j]
 ax.set(xlim=(-len(z)*.045,len(z)*1.038),ylim=[(-12,19.5),(-15,21),(-7,6.5),(-.69,.70)][j],xticks=ticks,yticks=[[-10,0,10],[-10,0,10,20],[-6,-3,0,3,6],[-.6,-.3,0,.3,.6]][j])
 ax.tick_params(pad=4,labelsize=9.1)
 txt(l+w/2,.963,name,11.2,INK,True)
 ax.annotate(f'GPX3  {int(star.full_pp_rank)}/{len(z):,}',(star.full_pp_rank,star.full_pp),xycoords='data',xytext=(.965,[.866,.865,.818,.89][j]),textcoords='axes fraction',ha='right',va='center',color=ROSE,fontsize=9.4,fontweight='bold',arrowprops=dict(arrowstyle='-',color=ROSE,shrinkA=3,shrinkB=5,lw=.85))
txt(.019,.855,'Extracellular enrichment (pp)',10.1,rot=90)
txt(.523,.735,'Gene rank within study',10.4)
handles=[Line2D([],[],ls='',marker=m,ms=s,color=c,label=l) for l,m,c,s in [('GPX3','D',ROSE,6.6),('Other eight candidates','o',GOLD,6.6),('Remaining genes','o',BLUE,4.6)]]
f.legend(handles=handles,loc='center',bbox_to_anchor=(.523,.711),ncol=3,frameon=False,handletextpad=.15,columnspacing=2,fontsize=9.6)
panel(.012,.677,'B')
left=.119; width=.787; low=.435; ht=.201
ax=f.add_axes([left,low,width,ht]);ax.axis('off')
norm=AsinhNorm(linear_width=.04,vmin=-20,vmax=20)
cm=LinearSegmentedColormap.from_list('signed', [ROSE,'#FCFCFC',BLUE],N=1025)
ax.pcolormesh(np.arange(19),np.arange(10),mat.values,cmap=cm,norm=norm,edgecolors='white',linewidth=.8,antialiased=False)
ax.set(xlim=(0,18),ylim=(9,0))
for v in [4,8,9]:ax.axvline(v,color='white',lw=3.6)
for i,name in enumerate(genes):
 yy=low+ht*(8.5-i)/9
 txt(left-.012,yy,name,10,INK,i<3,'right')
 txt(.952,yy,f'{sum(mat.iloc[i]>0)}/18',9.5,BLUE if i<3 else INK,i<3)
 for j,val in enumerate(mat.iloc[i]):
  if not ok.iloc[i,j]:ax.plot(j+.5,i+.5,marker='x',color='white',ms=8.5,mew=1.8)
  elif val<=0:ax.plot(j+.5,i+.5,marker='_',color='#6F2331',ms=6.8,mew=1.4)
for j,s in enumerate(labels):txt(left+(j+.5)*width/18,.649,s,9.2)
for lo,hi,name in [(0,4,'Calgary'),(4,8,'Edinburgh'),(8,9,'Washington'),(9,18,'Hamburg')]:
 txt(left+width*(lo+hi)/36,.675,name,10.5,INK,True)
 f.add_artist(Line2D([left+width*lo/18+.003,left+width*hi/18-.003],[.663,.663],transform=f.transFigure,color=LIGHT,lw=.8))
txt(.952,.649,'Positive',9.1,INK,True)
cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=f.add_axes([.103,.406,.503,.012]),orientation='horizontal')
cb.set_ticks([-20,-2,-.2,0,.2,2,20],labels=['−20','−2','−0.2','0','0.2','2','20']);cb.outline.set_visible(False);cb.ax.minorticks_off();cb.ax.tick_params(labelsize=8.2,pad=4)
txt(.355,.366,'Extracellular enrichment (pp)',9.8)
txt(.66,.408,'−',15,'#6F2331',True);txt(.68,.408,'Nonpositive',9.4,INK,False,'left')
txt(.66,.382,'×',13,GRAY,True);txt(.68,.382,'Failed ≥1 filter',9.4,INK,False,'left')
panel(.012,.329,'C');panel(.576,.329,'D')
# Shared colour and size keys. The p-value transformation is labelled at the plotted values.
sig=LinearSegmentedColormap.from_list('strength',[(0,GOLD),(.22,ROSE),(1,BLUE)],N=512)
sn=Normalize(vmin=1,vmax=16)
def bubbles(data,rect,isgo):
 aa=f.add_axes(rect);aa.set_axisbelow(True)
 aa.set(xlim=(1.32,5.18) if isgo else (1.68,3.56),ylim=(len(data)-.38,-.62),xticks=[1.5,2,2.5,3,3.5,4,4.5,5] if isgo else [2,2.5,3,3.5],yticks=range(len(data)),yticklabels=[],xlabel='Fold enrichment')
 aa.tick_params(labelsize=9.1,pad=5);aa.grid(axis='x',color=GRID,lw=.65);aa.grid(axis='y',color='#EEF1F4',lw=.6)
 if isgo:
  for n in [2.5,5.5]:
   aa.axhline(n,lw=1,color=LIGHT,xmin=-1.11,xmax=1,clip_on=False)
 labels={'GO:0019882':'Antigen processing and\npresentation','GO:0097435':'Supramolecular fiber\norganization','GO:0030134':'COPII-coated ER to Golgi\ntransport vesicle','GO:0023026':'MHC class II protein\ncomplex binding','hsa04612':'Antigen processing\nand presentation','hsa04820':'Cytoskeleton in\nmuscle cells','hsa04512':'ECM–receptor\ninteraction'}
 for i,(k,r) in enumerate(data.iterrows()):
  word=labels.get(k,r.Description[0].upper()+r.Description[1:])
  aa.text(-.05,i,word,ha='right',va='center',transform=aa.get_yaxis_transform(),fontsize=9.35,linespacing=1.05,color=INK,weight='bold' if k=='GO:0070062' else 'normal')
  if isgo and i%3==1:
   aa.text(-1.045,i,r.category,transform=aa.get_yaxis_transform(),fontsize=9.8,color=BLUE,weight='bold',ha='center',va='center')
 aa.scatter(data.FoldEnrichment,np.arange(len(data)),s=data.Count*3.95,c=-np.log10(data['p.adjust']),cmap=sig,norm=sn,edgecolors='#2E394A',lw=.45,zorder=4)
bubbles(C,[.304,.097,.243,.230],True)
bubbles(D,[.793,.097,.181,.230],False)
txt(.094,.036,'Gene count',9.6,INK,True,'left')
for j,n in enumerate([10,25,50,100]):
 x=.221+.072*j
 f.add_artist(Line2D([x],[.036],marker='o',markersize=np.sqrt(n*3.95),color='#ABB7C3',markeredgecolor=INK,markeredgewidth=.45,linestyle='none',transform=f.transFigure))
 txt(x+.017,.036,str(n),9.2,INK,False,'left')
txt(.594,.036,'−log₁₀(BH-adjusted P)',9.7,INK,True)
cbar=f.colorbar(mpl.cm.ScalarMappable(norm=sn,cmap=sig),cax=f.add_axes([.706,.035,.252,.012]),orientation='horizontal',ticks=[1,4,8,12,16]);cbar.outline.set_visible(False);cbar.ax.tick_params(labelsize=8.8,pad=3)
f.savefig(out/'Figure_3.pdf')
f.savefig(out/'Figure_3.png',dpi=225)
f.savefig(root/'preview'/'f3.png',dpi=102)
plt.close(f)
