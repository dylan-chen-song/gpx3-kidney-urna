from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt, colors
from matplotlib.patches import Rectangle
root=Path(__file__).resolve().parent
out=root/'figures';out.mkdir(exist_ok=True)
s=pd.read_csv(root/'results/joint_sets.csv')
a=pd.read_csv(root/'results/candidates_9.csv').set_index('gene')
b=pd.read_csv(root/'results/candidates_127.csv').set_index('gene')
b=b[(b.joint_BH<.05)&(b.set9==0)]
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42})
fig=plt.figure(figsize=(10,10.9),facecolor='white')
ax=fig.add_axes([0,0,1,1]); ax.set(xlim=(0,10),ylim=(10.9,0)); ax.axis('off')
ink='#153347';teal='#096c6f';gray='#536d7c'
def label(x,y,s,fs=11,c=ink,w='normal',ha='left'):
    ax.text(x,y,s,fontsize=fs,va='center',ha=ha,color=c,fontweight=w)
def rect(x,y,w,h,c): ax.add_patch(Rectangle((x,y),w,h,color=c,lw=0))
def mid(x,y,s,fs=11,c=ink,w='normal'): label(x,y,s,fs,c,w,'center')
label(.38,.4,'Kidney extracellular RNA candidates in urinary EVs',18,ink,'bold')
label(.4,.78,'Disease contrasts across three cohorts   /   Equal weight per cohort',11,gray)
label(.4,1.25,'A    How often does a candidate have a higher fold change than a background gene?',11.6,teal,'bold')
xs=[3.48,4.78,6.08,7.5,8.96]
for x,t in zip(xs,['Dwivedi','Zhao','Zhu','Mean','BH q']): mid(x,1.64,t,10,gray,'bold')
for i,row in s.iterrows():
    y=2.01+.41*i
    rect(.4,y-.19,9.2,.38,'#edf4f6' if i==0 else '#f5f8fa')
    label(.51,y,['Strict  (6 vs 35)','Extended  (67 vs 160)'][i],10.8,ink,'bold')
    for j,k in enumerate(['Dwivedi','Zhao','Zhu','mean_concordance','BH']):
        mid(xs[j],y, f'{row[k]:.1%}' if j<4 else f'{row[k]:.4f}',11.2,teal if j>=3 and i==0 else ink,'bold' if j>=3 else 'normal')
label(.4,2.85,'50% indicates no shift. Two-sided gene-label permutations, BH correction across both sets.',9.6,gray)
label(.4,3.31,'B    Individual fold changes and joint urinary EV evidence',12,teal,'bold')
xx=[2.45,4.02,5.5,6.98,8.82]
for x,t in zip(xx,['Calgary','Dwivedi','Zhao','Zhu','EV joint q']):mid(x,3.73,t,10.8,ink,'bold')
for x,t in zip(xx,['Tissue, extra.','Urinary EV','Urinary EV','Urinary EV','10,431 genes']):mid(x,3.95,t,9.2,gray)
cmap=colors.LinearSegmentedColormap.from_list('fc',['#17638c','#a4d2df','#f6f7f5','#f2b27a','#a84121'])
for start,data,title in [(4.32,a,'All nine strict candidates'),(7.99,b,'Additional extended candidates with joint q < 0.05')]:
    label(.42,start,title,10.4,teal,'bold')
    for i,(gene,row) in enumerate(data.iterrows()):
        y=start+.34+.355*i
        label(.43,y,gene,10.7,ink,'bold')
        for x,key in zip(xx,['tissue_FC','Dwivedi_FC','Zhao_FC','Zhu_FC']):
            v=row[key]; m=pd.isna(v)
            t=0 if m else np.log2(v)
            rect(x-.716,y-.169,1.432,.338,'#e6ebed' if m else cmap(np.clip((t+2)/4,0,1)))
            mid(x,y,'—' if m else f'{v:.2f}×',10.5,'white' if abs(t)>1.5 else ink)
        q=row.joint_BH
        mid(xx[4],y,'—' if pd.isna(q) else (f'{q:.2g}' if q<.001 else f'{q:.4f}'),10.6,teal if q<.05 else gray,'bold' if q<.05 else 'normal')
label(.4,10.13,'Blue = lower (≤0.25×)     White = 1×     Orange = higher (≥4×)     — = unavailable or ineligible',9.6,gray)
label(.4,10.45,'Tissue shows extracellular CPM ratios only. Joint q uses signed Stouffer Z across urinary EV cohorts only.',9.4,gray)
fig.savefig(out/'joint.png',dpi=210);fig.savefig(out/'joint.pdf')
