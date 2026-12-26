from PIL import Image,ImageDraw,ImageFont
import pandas as pd,numpy as np
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from functools import lru_cache
@lru_cache(None)
def font(n,b):return ImageFont.truetype('/System/Library/Fonts/Hiragino Sans GB.ttc',n,index=b)
def t(x,y,s,n=25,c='#172e42',b=0,anc='lm'):d.text((x,y),s,fill=c,font=font(n,b),anchor=anc)
im=Image.new('RGB',(1620,976),'#f6f9fb');d=ImageDraw.Draw(im)
t(60,65,'GPX3 朝向候选暗区的比例与局部背景接近',44,b=1)
t(62,128,'Calgary   /   同核、同距离带比较   /   正值偏向候选暗区，负值背离候选暗区',26,'#50687c')
a=pd.read_csv('all_genes.csv');s=pd.read_csv('panel_support.csv')
sm=pd.read_csv('same_points.csv');sm=sm[(sm.support==1)&(sm.group=='PT')]
assert len(a[a['mode']=='A'])==989
def val(f,k):return f[(f.gene=='GPX3')&(f['mode']==k)].iloc[0]
conv=lambda x:int(935+21*x)
d.rounded_rectangle((36,177,1584,851),16,fill='white')
for x,v in [(62,'分析范围'),(395,'供体'),(490,'点数'),(1230,'差值与 95% 区间（百分点）')]:t(x,219,v,22,b=1)
for a1 in range(-15,11,5):
 x=conv(a1);t(x,219,str(a1),21,anc='mm');d.line((x,250,x,825),fill='#8ca4b2' if a1==0 else '#e5eef2',width=3 if not a1 else 2)
for i,(label,v) in enumerate([('A   全部可比供体',val(a,'A')),('A   掩膜优先',val(s,'A')),('B   统一最近核',val(s,'B')),('C   仅原掩膜内',val(s,'C')),('D   仅原掩膜外',val(s,'D')),('同点子集   对全背景',sm.iloc[1]),('同点子集   对 PT 标记组',sm.iloc[0])]):
 y=288+77*i+int(i>0)*19+int(i>=5)*25;c='#0b7878' if i in (1,2,3,4) else '#ac562d' if i>=5 else '#54688a'
 t(65,y,label,25,c,1);t(425,y,str(int(v.donors)),24,anc='mm');t(559,y,f'{int(v.n):,}',24,anc='rm')
 xl=conv(v.lo);xr=conv(v.hi);x=conv(v['diff']);d.line((xl,y,xr,y),fill=c,width=5);d.ellipse((x-9,y-9,x+9,y+9),fill=c)
 t(1230,y,f"{v['diff']:+.2f}  [{v.lo:.2f}, {v.hi:.2f}]",24,c,1)
t(60,894,'首行保留全部可比供体。其余各行按每位供体至少 20 个可比点、3 个候选区域筛选，属于事后敏感性分析。',23)
t(60,938,'末两行使用相同的 975 个 GPX3 点。区间来自供体自举，未计入解剖判读误差。候选暗区方向仅作极性代理。',22,'#50687c')
im.save('GPX3_polarity.png');im.resize((972,586)).save('check.jpg',quality=92)
base=a[a['mode']=='A'][['gene','observed','n','regions','donors','positive','t','ref','diff','dcos','p_sign']].copy()
more=s[s['mode']=='A'].drop(columns='mode').copy()
v=base.merge(more,on='gene',suffixes=('_all','_support'),validate='1:1')
v['GPX3']=v.gene=='GPX3'
v.sort_values(['GPX3','sufficient','n_all'],ascending=False).drop(columns='GPX3').to_csv('GPX3_polarity_989.csv',index=False)
# lossless compressed inputs to reproduce the group tables
for key in ['anchors','sectors']:
 f=pd.read_csv(key+'.csv.gz');np.savez_compressed(key+'.npz',**{c:(f[c].values.astype('U7') if f[c].dtype=='object' else f[c].values) for c in f})
