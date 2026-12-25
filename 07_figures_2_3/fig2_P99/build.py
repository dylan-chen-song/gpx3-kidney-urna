"""Replace D only, retaining the approved A–C and E panels. Run with Python 3.12."""
from pathlib import Path
import json,hashlib,math
import pymupdf as pdf, numpy as np,pandas as pd
from PIL import Image
import blurhash
from palette import BLUE,ROSE,GOLD
P=Path(__file__).resolve().parent
I=P/'inputs';O=P/'figures';R=P/'preview'
for dr in [O,R]: dr.mkdir(exist_ok=True)
neg=pd.read_csv(I/'negative_probe_totals.csv',dtype={'unit':str})
g=pd.read_csv(I/'GPX3_counts.csv',dtype={'unit':str})
assert not neg.duplicated(['pkg','unit','probe']).any()
per=neg.groupby(['pkg','probe'],as_index=False).total.sum()
q=per.groupby('pkg').total.quantile(.99,interpolation='linear')
g['probe_n']=g.pkg.map(per.groupby('pkg').size())
g['probe_P99']=g.pkg.map(q)
assert np.allclose(g.B_total,g.probe_P99,rtol=0,atol=1e-7)
g['ratio']=g.total/g.probe_P99
order=['1A','2A','3A','4A','B1','B2','B3','N','W']+['H'+str(i) for i in range(1,10)]
assert len(g)==18 and g.figure_label.is_unique and (g.ratio>1).all()
g=g.set_index('figure_label').loc[order].reset_index()
assert g.probe_n.tolist()==[19]*8+[10]+[20]*9
g.to_csv(O/'Figure_2D_data.csv',index=False)
src=pdf.open(I/'Figure_2_AE.pdf');orig=src[0]
assert orig.rect==pdf.Rect(0,0,1152,1246)
d=pdf.open();page=d.new_page(width=1152,height=1246)
for rc in [(0,0,1152,487),(308,487,1152,1246),(5,494,33,525)]:
 box=pdf.Rect(rc);page.show_pdf_page(box,src,0,clip=box)
def col(h):
 return tuple(int(h[i:i+2],16)/255 for i in [1,3,5])
ink='#132F41';pale='#D7E1EA';bg='#92AFCB'
def text(x,y,s,size=12,c=ink,b=False,align='center'):
 font='hebo' if b else 'helv';l=pdf.get_text_length(s,fontname=font,fontsize=size)
 x=x-{'center':.5,'left':0,'right':1}[align]*l
 assert x>=1 and x+l<306,(s,x,l)
 page.insert_text((x,y),s,fontname=font,fontsize=size,color=col(c))
def line(x,y,X,Y,c,w=1,ds=None):page.draw_line((x,y),(X,Y),color=col(c),width=w,dashes=ds)
def marker(x,y):
 page.draw_polyline([(x-5.3,y),(x,y-5.3),(x+5.3,y),(x,y+5.3)],closePath=True,color=col('#FFFFFF'),fill=col(ROSE),width=.6)
line(49,500,49,515,GOLD,2.0)
text(56,512,'P99',12,b=True,align='left')
marker(119,508)
text(130,512,'GPX3 / P99',12,b=True,align='left')
text(296,512,'18/18 > 1×',12,BLUE,True,'right')
line(10,534,299,534,pale)
xx=lambda z:53+43*math.log10(z)
y=542
for j,(st,group) in enumerate(g.groupby('study',sort=False)):
 text(12,y+14,st,13.6,ink,True,'left')
 top=y+23;step=28.0;bot=top+step*len(group)
 for k in range(5):
  x=xx(10**k);line(x,top,x,bot,GOLD if k==0 else pale,1.75 if k==0 else .75)
 for a,r in enumerate(group.itertuples()):
  cy=top+step*(a+.5);x=xx(r.ratio)
  text(39,cy+4,r.figure_label,11.8,ink,False,'right')
  line(xx(1)+.8,cy,x,cy,BLUE,1.65)
  marker(x,cy)
  text(297,cy+4,f'{r.ratio:,.2f}×',11.3,ink,False,'right')
 if j<3:line(10,bot+6,299,bot+6,pale,.74)
 y=bot+12
for k,s in enumerate(['1','10','100','1,000','10,000']):text(xx(10**k),bot+18,s,11.1)
text(149,bot+40,'GPX3 count / negative-probe P99',12.25)
assert bot+40<1245
d.save(O/'Figure_2.pdf',garbage=4,deflate=True)
result=pdf.open(O/'Figure_2.pdf');p=result[0]
for sc in (1,2):
 for clip in [pdf.Rect(0,0,1152,486),pdf.Rect(310,489,1152,1246)]:
  kw={'clip':clip,'matrix':pdf.Matrix(sc,sc)}
  assert orig.get_pixmap(**kw).samples==p.get_pixmap(**kw).samples
p.get_pixmap().save(R/'Figure_2.png')
png=O/'Figure_2.png';p.get_pixmap(matrix=pdf.Matrix(2.5,2.5)).save(png)
im=Image.open(png).convert('RGB');w,h=im.size;im.thumbnail((60,60))
data=dict(w=w,h=h,sha=hashlib.sha256(png.read_bytes()).hexdigest(),blurhash=blurhash.encode([[im.getpixel((x,y)) for x in range(im.width)] for y in range(im.height)],4,3))
(R/'check.json').write_text(json.dumps(data))
print('P99 matches all 18 frozen values. A-C and E unchanged at both resolutions.',bot, g.ratio.min(),g.ratio.max())
