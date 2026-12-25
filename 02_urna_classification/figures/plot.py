"""Recreate the three figures using exported tables only. Run from the project root."""
from pathlib import Path
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm,LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import ScalarFormatter
mpl.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aa7b1','axes.linewidth':.75,'text.color':'#1b3349','axes.labelcolor':'#1b3349','xtick.color':'#354958','ytick.color':'#354958','xtick.major.size':3,'ytick.major.size':3,'legend.frameon':False,'legend.fontsize':9,'svg.fonttype':'none','svg.hashsalt':'GPX3','axes.axisbelow':True})
def read(s):return pd.read_csv('results/'+s+'.csv',dtype={'unit':str,'slide':str})
r=read('R4_by_unit');sg=r.study.unique();gr=r.groupby('study',sort=False)
x=np.arange(len(r))+gr.ngroup().values*1.5;units=r.unit.tolist();cent=[x[g.index].mean() for _,g in gr]
r[['study','unit','pkg']].assign(x=x).to_csv('figures/unit_order.csv',index=False)
colors=['#007e79','#bc4d24','#7756af','#3263a6'];C='#117f80';O='#da8940';U='#c5ced5';B='#97669e';D='#1e3550';F='#b64b2d'
def figure():
 f,ax=plt.subplots(2,2,figsize=(12.7,8.25));f.subplots_adjust(left=.08,right=.98,bottom=.11,top=.93,hspace=.52,wspace=.27)
 for a,l in zip(ax.flat,'ABCD'):
  a.text(-.135,1.075,l,transform=a.transAxes,fontsize=16,weight='bold')
  a.grid(axis='y',color='#e4e9ec',lw=.65)
 return f,ax.flat
def save(f,k):
 for ext in ['svg','png']:f.savefig(f'figures/Figure{k}.'+ext,dpi=230,bbox_inches='tight',pad_inches=.18,metadata={'Date':None} if ext=='svg' else None)
 plt.close(f)
def group(a):
 a.set_xticks(cent,['Calgary','Edin.','Wash.','Hamburg'],fontsize=9);a.set_xlim(-1,x[-1]+1)
 for i in np.flatnonzero(np.diff(x)>1):a.axvline((x[i]+x[i+1])/2,color='#d8dfe3',lw=.8)
def leg(a,n=3):a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=n,borderaxespad=0,columnspacing=1.15,handletextpad=.45)
def stacked(a,items):
 group(a);base=np.zeros(len(r))
 for var,name,col in items:
  z=r[var].values*100;a.bar(x,z,bottom=base,width=.86,label=name,color=col);base+=z
 assert np.allclose(base,100)
 a.set_ylim(0,100);a.set_ylabel('Unassigned GPX3 (%)');leg(a,len(items))
def pair(a,left,right,lab1,lab2,ylabel):
 group(a);a.vlines(x,left,right,lw=1.4,color='#8495a1')
 for v,m,c,l in [(left,'o',C,lab1),(right,'D',F,lab2)]:a.scatter(x,v,marker=m,s=22,ec='white',lw=.4,c=c,label=l,zorder=3)
 a.set_ylabel(ylabel);leg(a)
f,(a,b,c,d)=figure();t=pd.read_csv('figures/Fig3_ecdf.csv',dtype={'unit':str});t=t[t.unit==units[0]]
for j,l,col in [('inside','Inside grids',C),('GPX3','Unassigned GPX3',F)]:
 z=t[t.distribution==j];a.plot(z.score,z['quantile'],label=l,color=col,lw=2)
a.axvline(t['T'].iat[0],color=D,ls='--',lw=1.2,label='Q10');a.set(xlabel='Maximum cosine similarity',ylabel='Cumulative fraction',xlim=(0,1),ylim=(0,1));leg(a)
stacked(b,[('p_C','Cell-like',C),('p_O','Other',O),('p_U','U',U)])
sen=read('sensitivity');tx=sen[sen.config=='g3_s2.5_b0.4_tx_Q10'].set_index('unit').loc[units]
pair(c,100*r.p_C,100*tx.p_C,'Grid Q10','Transcript Q10','Cell-like / N (%)');c.set_ylim(0,100)
z=sen[sen.weight=='grid'].groupby('unit').p_C.agg(['min','max']).loc[units]*100
group(d);d.vlines(x,z['min'],z['max'],lw=2.3,color='#96aebe',label='24 settings');d.scatter(x,100*r.p_C,color=D,s=24,label='Primary',zorder=4);leg(d);d.set_ylim(0,100);d.set_ylabel('Cell-like / N (%)');save(f,3)
f,(a,b,c,d)=figure();ctrl=read('control_by_probe');group(a);group(b)
for j,unit in enumerate(units):
 vals=ctrl[ctrl.unit==unit].sort_values('probe').O
 a.scatter(x[j]+np.linspace(-.31,.31,len(vals)),vals,s=10,color='#798f9e',alpha=.65,label='Negative probes' if not j else None)
a.scatter(x,r.B,s=48,marker='_',color=B,lw=2.1,label='P99');a.scatter(x,r.O,color=F,marker='D',s=19,label='GPX3');a.set_yscale('symlog',linthresh=1);a.set_ylim(-.13,5e5);a.set_yticks([0,1,10,100,1000,10000,100000],['0','1','10','100','1,000','10,000','100,000']);a.set_ylabel('Other (points)');leg(a)
v=r.B>0;b.scatter(x[v],r.O_over_B[v],color=C,s=25);b.set_yscale('log');b.axhline(1,color=D,ls='--',lw=1);b.set_ylim(.65,r.O_over_B[v].max()*3);b.set_ylabel('GPX3 Other / P99')
b.scatter(x[~v],np.ones(sum(~v))*.975,transform=b.get_xaxis_transform(),marker='^',s=46,color=F,label='P99 = 0');leg(b)
stacked(c,[('p_C','Cell-like',C),('p_bg','Background',B),('p_R','Residual',O),('p_U','U',U)])
group(d);d.axhline(0,c=D,lw=1,ls='--');d.vlines(x,0,100*(r.p_Rmax-r.p_R),color='#a1bac1',lw=1.6);d.scatter(x,100*(r.p_Rmax-r.p_R),s=26,color=C);d.set_ylabel('Residual, max − P99 (pp)');save(f,4)
f,(a,b,c,d)=figure();five=read('R5_by_unit');v,w=[five[five.denominator==j].set_index('unit').loc[units] for j in ['all','outside']]
for e in [a,b,c]:e.axhline(0,color='#637580',ls='--',lw=.9)
a.set_xticks([0,1,2],[r'$\Delta_0$',r'$\Delta_1$',r'$\Delta_{2,one}$']);a.set_ylabel('All points · excess (pp)');a.set_xlim(-.17,2.17)
for j,study in enumerate(sg):
 u=v[v.study==study];cc=colors[j];vals=u[['delta0','delta1','delta2_one']].values
 a.plot(np.arange(3),vals.T,alpha=.33,lw=.92,marker='o',ms=3,color=cc)
 a.plot(np.arange(3),vals.mean(0),lw=2,marker='o',ms=5,markeredgecolor='white',mew=.6,color=cc,label=study)
 b.scatter(u.delta2_one,u.delta2_sym,color=cc,alpha=.88,s=34,ec='white',lw=.45,label=study,zorder=3)
leg(a,4);leg(b,4);b.axvline(0,color='#637580',ls='--',lw=.9);b.plot([-1,11],[-1,11],lw=1,color='#8a99a3');b.set(xlabel=r'All points · $\Delta_{2,one}$ (pp)',ylabel=r'All points · $\Delta_{2,sym}$ (pp)')
pair(c,w.delta2_one,w.delta2_sym,r'$\Delta_{2,one}$',r'$\Delta_{2,sym}$','Unassigned · excess (pp)')
data=read('R5_sensitivity_study');idx=pd.MultiIndex.from_product([['all','outside'],sg],names=['denominator','study'])
mat=data.pivot(index=['denominator','study'],columns=['scale','setting'],values='delta2_one').loc[idx]
mat=mat[[(64,'grid_Q5'),(64,'grid_Q10'),(64,'grid_Q20'),(64,'tx_Q10'),(32,'grid_Q10'),(128,'grid_Q10'),(64,'exclude_U')]]
pr=read('R5_by_study').set_index(['denominator','study']).loc[idx]
A=np.column_stack((mat,pr.delta2_one_mean,pr.delta2_one_max))
cols=['Q5','Q10','Q20','Tx','32 µm','128 µm','−U','Mean','Max']
pd.DataFrame(A,index=idx,columns=cols).to_csv('figures/Fig5D.csv')
d.grid(False);cmap=LinearSegmentedColormap.from_list('signed',['#a54426','#f6f7f5','#056766']);norm=TwoSlopeNorm(vmin=-10,vcenter=0,vmax=10)
d.imshow(A,aspect='auto',norm=norm,cmap=cmap);d.set_xticks(range(len(cols)),cols,rotation=35,ha='right',fontsize=9)
d.set_yticks(range(8),[j+' · '+i for j in ['All','Out'] for i in ['C','E','W','H']],fontsize=9)
for ij,value in np.ndenumerate(A):
 i,j=ij;d.text(j,i,f'{value:.2f}',ha='center',va='center',fontsize=8.4,color='white' if abs(value)>=5.4 else D)
d.axhline(3.5,color=D,lw=1.5);d.set_xlabel(r'$\Delta_{2,one}$ (pp)');save(f,5)
