from pathlib import Path
import pandas as pd, numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.font_manager import FontProperties
D=Path(__file__).resolve().parent
s=pd.read_csv(D/'results/associations.csv').query("design=='same_slide'")
d=pd.read_csv(D/'results/EV_concordant_up.csv')
font=Path('/System/Library/Fonts/STHeiti Medium.ttc')
if font.exists(): zh=FontProperties(fname=str(font))
else: zh=FontProperties(family='Noto Sans CJK SC')
mpl.rcParams['pdf.fonttype']=42
fig=plt.figure(figsize=(11.7,10.5),facecolor='white')
ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,11.7);ax.set_ylim(10.5,0);ax.axis('off')
ink='#162e43'; muted='#496379';teal='#08736e';blue='#21668c';red='#ab4226'
def txt(x,y,t,sz=11,c=ink,ha='left',bold=False):
    kw={'fontproperties':zh} if any(ord(z)>1000 and z!='−' for z in str(t)) else {}
    ax.text(x,y,t,ha=ha,va='center',fontsize=sz,color=c,weight='bold' if bold else 'normal',**kw)
def mid(x,y,t,*p):txt(x,y,t,*p,ha='center')
def box(x,y,w,h,c):ax.add_patch(Rectangle((x,y),w,h,color=c,lw=0))
def line(x0,x1,y,c='#ccd9e1'):ax.plot([x0,x1],[y,y],lw=.8,color=c)
txt(.41,.44,'肾组织与尿液 EV 中的 mRNA 变化',21)
txt(.43,.88,'Calgary 同片比较（9 例 DKD，3 例非 DKD）    /    尿液 EV 三队列等权汇总    /    组织与尿液样本未配对',11.5,muted)
txt(.42,1.47,'A    144 个基因中，组织变化与尿液 EV 变化的相关性',14,teal)
x0=5.15
for x,t in [(1.3,'组织指标'),(x0,'Spearman 相关系数'),(8.36,'ρ'),(9.51,'P'),(10.62,'BH q')]:mid(x,1.93,t,11,muted)
for tick in [-.2,-.1,0,.1,.2]:
    x=x0+tick*10
    ax.plot([x,x],[2.14,4.02],lw=.9,color='#9bb1c1' if tick==0 else '#e1eaef')
    mid(x,4.2,f'{tick:.1f}',9,muted)
for i,(_,r) in enumerate(s.iterrows()):
    y=2.32+.38*i
    txt(.51,y,['总相对丰度','胞内相对丰度','胞外相对丰度','胞内占比','胞外占比'][i],11.4)
    x=x0+r.rho*10;c=red if r.rho>0 else blue
    ax.plot([x0,x],[y,y],lw=3,color=c,solid_capstyle='round');ax.scatter(x,y,s=49,c=c,zorder=5)
    for xc,t in zip([8.36,9.51,10.62],[f'{r.rho:+.3f}',f'{r.p_two_sided:.3f}',f'{r.BH_5_per_design:.3f}']):mid(xc,y,t,11.1)
line(.42,11.28,4.54)
txt(.42,4.92,'B    三套尿液 EV 均升高且联合 q < 0.05 的 9 个基因',14,teal)
xv=[2.33,3.49,4.65,5.87,7.32,8.5,9.68,10.84]
mid(4.08,5.39,'Calgary 组织变化',11.6,ink);mid(8.5,5.39,'尿液 EV 倍数',11.6,ink)
line(1.77,6.5,5.58);line(6.77,10.23,5.58)
txt(.5,5.83,'基因',10.8,muted)
for x,t in zip(xv,['总量','胞内','胞外','胞外占比','Dwivedi','Zhao','Zhu','EV 联合 q']):mid(x,5.83,t,10.6,muted)
for i,(_,r) in enumerate(d.iterrows()):
    y=6.25+.38*i+.09*(i>=4)+.09*(i>=7)
    txt(.49,y,r.gene,11.3,ink,bold=r.gene=='GPX3')
    for j,k in enumerate(['shared_CPM_change_pct','shared_inside_CPM_change_pct','shared_ex_CPM_change_pct','shared_extra_pct_delta_pp','Dwivedi_FC','Zhao_FC','Zhu_FC']):
        v=r[k];up=(v>0 if j<4 else v>1)
        c='#fae4d7' if up else '#dcecf6'
        box(xv[j]-(.635 if j==3 else .56),y-.179,1.27 if j==3 else 1.12,.358,c)
        mid(xv[j],y,f'{v:+.1f}%' if j<3 else f'{v:+.2f}' if j==3 else f'{v:.2f}×',10.8,red if up else blue)
    mid(xv[-1],y,f'{r.joint_BH:.4f}' if r.joint_BH>=.0001 else f'{r.joint_BH:.1e}',10.6)
txt(.43,9.96,'蓝色为降低，橙色为升高。组织前三列为相对丰度变化率，胞外占比变化单位为百分点。',10.5,muted)
txt(.43,10.27,'A 按 5 项相关检验校正。B 按 10,431 个尿液 EV 共有基因校正，组织数值仅展示方向和幅度。',10.5,muted)
out=D/'figures';out.mkdir(exist_ok=True)
fig.savefig(out/'overview.png',dpi=190);fig.savefig(out/'overview.pdf')
