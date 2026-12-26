"""Reproduce GPX3 Figure 5 from frozen urinary EV and same-slide kidney tables."""
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import numpy as np,pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.patches import Rectangle
from statistics import NormalDist
from math import erfc,sqrt
from palette import *
root=Path(__file__).resolve().parent;I=root/'inputs';O=root/'figures';T=root/'Figure_5_tables';P=root/'preview'
for d in [O,T,P]:d.mkdir(exist_ok=True)
ev=pd.read_csv(I/'EV_common.csv').set_index('gene',verify_integrity=True)
t=pd.read_csv(I/'matched_144.csv').set_index('gene',verify_integrity=True)
assoc=pd.read_csv(I/'associations.csv').query('design=="same_slide"').set_index('measure')
studies=['Dwivedi','Zhao','Zhu']
col=[x+'_log2FC' for x in studies]
gp=pd.read_csv(I/'GPX3.csv').query('role=="main"').set_index('study').loc[studies]
ss=pd.read_csv(I/'Summary.csv').set_index('study').loc[studies]
assert len(ev)==10431 and len(t)==144 and len(assoc)==5
assert (t.pass_full==4).all() and (gp.n_case+gp.n_control).sum()==98
assert (gp.n_case==ss.n_case).all() and (gp.n_control==ss.n_ctrl).all()
def bh(p):
 p=np.array(p);k=p.argsort();z=np.zeros(len(k));z[k]=np.minimum.accumulate((p[k]*len(k)/np.arange(1,len(k)+1))[::-1])[::-1];return z
sigs=[]
for st in studies:
 for key in ['log2FC','FC','p','BH']:assert np.isclose(gp.loc[st,key],ev.loc['GPX3',st+'_'+key],rtol=1e-8,atol=1e-14)
 assert np.allclose(2**ev[st+'_log2FC'],ev[st+'_FC'])
 z=np.sign(ev[st+'_log2FC'].values)*np.array([-NormalDist().inv_cdf(x/2) for x in ev[st+'_p']])
 assert np.allclose(z,ev[st+'_Z'],atol=1e-9);sigs.append(z)
z=sum(sigs)/sqrt(3);assert np.allclose(z,ev.joint_Z,atol=1e-9)
jp=np.array([erfc(abs(x)/sqrt(2)) for x in z])
assert np.allclose(jp,ev.joint_P,rtol=1e-7,atol=1e-14) and np.allclose(bh(jp),ev.joint_BH,rtol=1e-7,atol=1e-14)
assert (gp.FC>1).all() and (gp.BH<.05).sum()==1
rr=ev.sort_values('joint_Z',ascending=False)[['joint_Z','joint_P','joint_BH']].copy()
rr['rank_by_signed_Z']=rr.joint_Z.rank(ascending=False,method='min').astype(int)
g=rr.loc['GPX3'];assert g.rank_by_signed_Z==16 and rr.joint_Z.eq(g.joint_Z).sum()==1
assert np.allclose(t[col],ev.loc[t.index,col])
score=(t[col].rank(axis=0,method='average')-.5).mean(axis=1)*100/len(t)
assert np.allclose(t.EV_rank_144,score)
for m,row in assoc.iterrows():
 assert np.isclose(t['shared_'+m].rank().corr(score.rank()),row.rho)
assert np.allclose(bh(assoc.p_two_sided),assoc.BH_5_per_design)
assert (assoc.BH_5_per_design>.05).all()
assert list(assoc.index)==['CPM_log2FC','inside_CPM_log2FC','ex_CPM_log2FC','inside_pct_delta_pp','extra_pct_delta_pp']
sel=(t[col]>0).all(axis=1)&(t.joint_BH<.05)&(t.joint_Z>0)
assert sel.equals(t.EV_3up_BH05) and sel.sum()==9 and set(t[sel & t.set9.eq(1)].index)=={'GPX3','MGP'}
tissue='shared_ex_CPM_log2FC'
h=t[sel].sort_values(tissue)
assert h.index[0]=='GPX3' and (h[tissue]<0).sum()==7
assert np.allclose(t.joint_BH,ev.loc[t.index,'joint_BH'])
gp.assign(tested=ss.tested).to_csv(T/'A_GPX3.csv');ev[col].to_csv(T/'A_common_profiles.csv')
rr.to_csv(T/'B_signed_Stouffer.csv');assoc.to_csv(T/'C_Spearman.csv')
t[[tissue,'EV_rank_144','EV_3up_BH05','set9']].to_csv(T/'D_kidney_vs_uEV.csv')
hh=h[[tissue,*col]].copy();hh.columns=['Calgary_extracellular',*studies]
(2**hh).assign(joint_BH=h.joint_BH).to_csv(T/'E_fold_changes.csv')
apply_matplotlib()
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.2,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'xtick.major.size':0,'ytick.major.size':0,'axes.labelpad':6,'axes.linewidth':.65,'axes.unicode_minus':True})
fig=plt.figure(figsize=(12.8,12.55),facecolor='white')
def txt(x,y,s,sz=10,c=INK,b=False,ha='center',rot=0):
 return fig.text(x,y,s,fontsize=sz,color=c,weight='bold' if b else 'normal',ha=ha,va='center',rotation=rot)
def panel(x,y,k):txt(x,y,k,17,INK,True,'left')
def ax(rect,grid='y'):
 a=fig.add_axes(rect);a.set_axisbelow(True);a.grid(axis=grid,color=GRID,lw=.68);a.tick_params(labelsize=9.6,pad=5);return a
def label(a,x,y,s,sz=10,c=INK,b=False,ha='left'):
 a.text(x,y,s,fontsize=sz,color=c,ha=ha,weight='bold' if b else 'normal',va='center',transform=a.transAxes)
def dot(x,y,col,m='o',size=6.1):
 fig.add_artist(Line2D([x],[y],marker=m,color=col,ms=size,ls='none',transform=fig.transFigure))
def line(x1,x2,y,c=LIGHT,w=.8):
 fig.add_artist(Line2D([x1,x2],[y,y],color=c,lw=w,transform=fig.transFigure))
def sci(v,n=3):
 if v>=.0001:return f'{v:.{n}g}'
 a,b=f'{v:.{n-1}e}'.split('e');return a+' × 10'+str(int(b)).translate(str.maketrans('-0123456789','⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
# A. Empirical distribution of all shared genes, one row per independent contrast.
panel(.012,.977,'A')
left=.245;w=.47;bottom=.779;height=.175
a=ax([left,bottom,w,height],'x');a.set(xlim=(-5,4),ylim=(-.5,2.5),yticks=[],xticks=[-5,-4,-3,-2,-1,0,1,2,3,4],xlabel='Urinary EV mRNA abundance (log₂ fold change)')
a.axvline(0,color=GRAY,ls=(0,(3,3)),lw=.95,zorder=2)
txt(.064,.973,'Cohort',10.1,INK,True,'left')
txt(.177,.973,'Group sizes',9.6,INK,True)
txt(.475,.973,'10,431 shared genes',10.1,INK,True)
dot(.748,.973,ROSE,'D',6.5);txt(.799,.973,'GPX3 FC',9.8,INK,True)
txt(.927,.973,'BH-adjusted P',9.8,INK,True)
line(.057,.985,.956)
desc=['Macro vs normo','DN vs DM','DN vs DM']
for i,st in enumerate(studies):
 y=2-i;yf=bottom+height*(y+.5)/3;r=gp.loc[st]
 txt(.064,yf+.008,st,11.2,INK,True,'left');txt(.064,yf-.009,desc[i],9.1,INK,False,'left')
 txt(.177,yf,f'{r.n_case} vs {r.n_control}',10.3)
 v=ev[st+'_log2FC'].values
 # Density from histogram with a fixed Gaussian smoothing width of 0.055 log2 units.
 edges=np.linspace(-5,4,901);x=(edges[1:]+edges[:-1])/2
 dens=np.histogram(v,bins=edges)[0];ker=np.exp(-.5*(np.arange(-25,26)/5.5)**2);dens=np.convolve(dens,ker/ker.sum(),'same')
 d=dens/dens.max()*.375
 a.fill_between(x,y-d,y+d,facecolor=tint(BLUE,.27),edgecolor='none',zorder=2)
 good=d>.002
 a.plot(x[good],(y+d)[good],lw=1.2,color=BLUE,zorder=3);a.plot(x[good],(y-d)[good],lw=1.2,color=BLUE,zorder=3)
 a.scatter(v,np.full(len(v),y),s=2.6,c=BLUE,lw=0,alpha=.2,rasterized=True,zorder=3)
 a.scatter([r.log2FC],[y],marker='D',s=90,c=ROSE,lw=.9,edgecolor='white',zorder=5)
 txt(.799,yf,f'{r.FC:.2f}×',12.1,ROSE,True)
 txt(.927,yf,(f'{r.BH:.6f}' if r.BH<.001 else f'{r.BH:.3f}'),10.9,INK,r.BH<.05)
 if i<2:line(.057,.229,yf-height/6,GRID);line(.739,.985,yf-height/6,GRID)
# B. All shared genes, with a magnified positive tail.
panel(.012,.692,'B');panel(.516,.692,'C')
a=ax([.075,.464,.397,.219])
a.set(xlim=(-130,10560),ylim=(-4.9,7.9),xticks=[1,2500,5000,7500,10431],xticklabels=['1','2,500','5,000','7,500','10,431'],yticks=[-4,-2,0,2,4,6],ylabel='Signed Stouffer Z',xlabel='Gene rank by signed Stouffer Z')
a.axhline(0,color=GRAY,lw=.8,ls=(0,(3,3)))
a.plot(np.arange(1,len(rr)+1),rr.joint_Z,lw=2.3,color=BLUE,solid_capstyle='round')
a.scatter(g.rank_by_signed_Z,g.joint_Z,s=70,color=ROSE,edgecolor='white',lw=.7,zorder=5,marker='D',clip_on=False)
a.annotate('GPX3   16 / 10,431',xy=(16,g.joint_Z),xytext=(1215,6.7),va='center',ha='left',fontsize=10.3,weight='bold',color=ROSE,arrowprops=dict(arrowstyle='-',color=ROSE,lw=1,shrinkB=5,relpos=(0,.5)))
label(a,.13,.819,f'Z = {g.joint_Z:.2f}',9.9)
label(a,.13,.736,'BH-adjusted P = '+sci(g.joint_BH),9.7)
ins=a.inset_axes([.586,.583,.39,.394]);ins.patch.set_facecolor('white');ins.set(ylim=(3.7,7.65),xlim=(-1,42),xticks=[1,16,40],yticks=[4,5,6,7])
ins.scatter(np.arange(1,41),rr.joint_Z.iloc[:40],color=BLUE,s=8,lw=0)
ins.scatter(16,g.joint_Z,color=ROSE,s=42,marker='D',edgecolor='white',lw=.55,zorder=5)
ins.tick_params(axis='both',labelsize=8.2,pad=2);ins.spines['left'].set_visible(True)
label(ins,.965,.809,'Top 40',8.4,INK,True,'right')
# C. The five tests share one correction family (same-slide tissue contrast).
labels=['Total CPM','Intracellular CPM','Extracellular CPM','Intracellular fraction','Extracellular fraction']
a=ax([.68,.464,.183,.197],'x')
a.set(xlim=(-.255,.255),ylim=(4.5,-.5),yticks=range(5),yticklabels=labels,xticks=[-.2,0,.2],xlabel='Spearman ρ')
a.tick_params(axis='y',labelsize=9.55,pad=9)
a.axvline(0,color=GRAY,lw=.9)
txt(.666,.681,'Calgary kidney',10.2,INK,True,'right');txt(.771,.681,'144 genes',10.2,INK,True);txt(.922,.681,'BH-adjusted P',9.6,INK,True)
for i,r in enumerate(assoc.itertuples()):
 col0=BLUE if r.rho<0 else GOLD
 a.hlines(i,0,r.rho,color=col0,lw=2.4)
 a.scatter(r.rho,i,c=col0,s=46,edgecolor='white',lw=.65,zorder=4)
 a.text(-.027 if r.rho>0 else .027,i,f'{r.rho:+.3f}'.replace('-','−'),fontsize=9.4,va='center',ha='right' if r.rho>0 else 'left',color=INK)
 a.text(1.32,i,sci(r.BH_5_per_design),fontsize=9.7,va='center',ha='center',color=INK,transform=a.get_yaxis_transform())
# D. Tissue and urinary measurements are paired only by gene.
panel(.012,.371,'D');panel(.516,.371,'E')
a=ax([.075,.103,.397,.243],'both')
a.set(xlim=(-3.3,1.65),ylim=(0,104),xticks=[-3,-2,-1,0,1],yticks=[0,20,40,60,80,100],xlabel='Calgary extracellular mRNA (log₂ fold change)',ylabel='Urinary EV change (mean percentile)')
a.axvline(0,ls=(0,(3,3)),color=GRAY,lw=.9)
for mask,col0,sz,m in [(~sel,BLUE,22,'o'),(sel&(t.index!='GPX3'),GOLD,48,'o'),(t.index=='GPX3',ROSE,87,'D')]:
 v=t.loc[mask]
 a.scatter(v[tissue],v.EV_rank_144,color=col0,alpha=.58 if sz==22 else 1,s=sz,marker=m,edgecolor='white',lw=.52,zorder=3)
r=t.loc['GPX3'];a.annotate('GPX3',xy=(r[tissue],r.EV_rank_144),xytext=(-2.02,92),fontsize=10.5,weight='bold',color=ROSE,ha='center',va='center',arrowprops=dict(arrowstyle='-',color=ROSE,lw=.9,shrinkB=5))
corr=assoc.loc['ex_CPM_log2FC'];label(a,.039,.154,('ρ = '+f'{corr.rho:.3f}').replace('-','−'),9.9,INK,True);label(a,.039,.068,'BH-adjusted P = '+sci(corr.BH_5_per_design),9.5)
for x0,name,c0,mark in [(.076,'GPX3',ROSE,'D'),(.162,'Other 8 genes in E',GOLD,'o'),(.335,'Remaining genes',tint(BLUE,.64),'o')]:
 dot(x0,.031,c0,mark);txt(x0+.012,.031,name,9.2,INK,False,'left')
# E. The nine are selected on urinary evidence, not on the sign in kidney.
l=.61;bottom=.090;ht=.234;width=.358
a=fig.add_axes([l,bottom,width,ht]);a.axis('off');a.set(xlim=(0,4.16),ylim=(9,0))
cm=LinearSegmentedColormap.from_list('fold',[BLUE,'#F7F9FB',GOLD],N=1025);norm=Normalize(-2.2,2.2)
assert np.abs(hh.values).max()<2.2
txt(l+width*.5/4.16,.366,'Kidney',10.3,INK,True)
txt(l+width*2.66/4.16,.366,'Urinary EVs',10.3,INK,True)
line(l,l+width/4.16,.353);line(l+width*1.16/4.16,l+width,.353)
for j,name in enumerate(['Extracellular',*studies]):
 x=j+(0 if not j else .16)
 txt(l+width*(x+.5)/4.16,.339,name,9.1,INK,True)
 for i,k in enumerate(hh.index):
  vv=hh.iloc[i,j];rgb0=cm(norm(vv))
  a.add_patch(Rectangle((x,i),1,1,fc=rgb0,ec='white',lw=1.3))
  a.text(x+.5,i+.515,f'{2**vv:.2f}×',color='white' if vv< -1.0 else INK,fontsize=9.7,weight='bold' if not i else 'normal',ha='center',va='center')
  if j==0:txt(l-.009,bottom+ht*(8.5-i)/9,k,9.6,ROSE if not i else INK,not i,'right')
a.add_patch(Rectangle((.007,.018),4.145,.963,fc='none',ec=ROSE,lw=1.22,clip_on=False))
bar=fig.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=fig.add_axes([.61,.054,.358,.011]),orientation='horizontal')
bar.set_ticks([-2,-1,0,1,2],labels=['0.25×','0.5×','1×','2×','4×']);bar.outline.set_visible(False);bar.ax.tick_params(labelsize=9.2,pad=4)
txt(.789,.014,'Relative mRNA abundance (fold change)',9.7)
fig.canvas.draw()
for v in fig.findobj(mpl.text.Text):
 if v.get_visible() and v.get_text() and v.get_window_extent().width>0:
  box=v.get_window_extent().transformed(fig.transFigure.inverted())
  assert min(box.x0,box.y0,1-box.x1,1-box.y1)>-.002,(v.get_text(),box)
fig.savefig(O/'Figure_5.pdf',dpi=300);fig.savefig(O/'Figure_5.png',dpi=300);fig.savefig(O/'Figure_5.svg',dpi=250);fig.savefig(P/'Figure_5_preview.png',dpi=102)
plt.close(fig)
