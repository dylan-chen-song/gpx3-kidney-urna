from PIL import Image,ImageDraw,ImageFont
import numpy as np,os,csv,sys
from pathlib import Path
font=ImageFont.truetype('/System/Library/Fonts/Helvetica.ttc',15)
w=Path(os.environ['W'])/'gdata'
rows=[r for r in csv.DictReader(open('screen.csv')) if int(r['pass'])]
rows=sorted(rows,key=lambda r:(bool(r['prior_fov']),int(r['cid'])))
print(len(rows),sum(not r['prior_fov'] for r in rows))
def pal(a):
 a=a.astype(float);lo,hi=np.percentile(a,[1,99.6]);return np.arcsinh(4*np.clip((a-lo)/(hi-lo),0,1))/np.arcsinh(4)
for k,r in enumerate(rows):
 if k%30==0: im=Image.new('RGB',(1200,1452),'#111822')
 f=r['fov'];i=int(r['cid']);x=int(r['x4']);y=int(r['y4']);s=100;sl=np.s_[y-s:y+s,x-s:x+s];d=np.load(w/(f+'_raw.npz'));a=np.load('fields/'+f+'.npz')
 g=pal(d['g'])[sl];b=pal(d['b'])[sl]
 img=np.uint8(np.minimum(255,g[:,:,None]*[180,235,190]+b[:,:,None]*[75,72,232]+[1,4,10]))
 p=a['z'][sl]==i
 e=(p!=np.roll(p,1,0))|(p!=np.roll(p,1,1));img[e]=[80,207,199]
 pic=Image.fromarray(img).resize((236,236));dr=ImageDraw.Draw(pic)
 for j in np.where((a['cid']==i)&a['vis'])[0]:
  pt=a['pt'][j];xx,yy=(a['xy'][j]/4-[x-s,y-s])*1.18;vx,vy=a['v'][j];c='#ffdb61' if pt else '#eeeeee'
  dr.ellipse((xx-2,yy-2,xx+2,yy+2),fill=c);dr.line((xx,yy,xx+vx*10,yy+vy*10),fill=c,width=2)
 dr.text((2,2),str(i)+' '+r['donor']+(' prev' if r['prior_fov'] else ''),fill='white',stroke_width=2,stroke_fill='black',font=font)
 im.paste(pic,(240*(k%5),242*(k%30//5)))
 if k%30==29 or k==len(rows)-1:im.save('blind%02d.jpg'%(k//30),quality=92)
