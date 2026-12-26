exec(open('atlas.py').read().split('for k,r in enumerate(rows):')[0])
for k,i in enumerate(map(int,open('selected.txt').read().split())):
 if k%10==0: im=Image.new('RGB',(1400,560),'#111822')
 r=next(r for r in rows if int(r['cid'])==i)
 f=r['fov'];x=int(r['x4']);y=int(r['y4']);s=100;sl=np.s_[y-s:y+s,x-s:x+s];d=np.load(w/(f+'_raw.npz'));a=np.load('fields/'+f+'.npz')
 g=pal(d['g'])[sl];b=pal(d['b'])[sl]
 img=np.uint8(np.minimum(255,g[:,:,None]*[180,235,190]+b[:,:,None]*[75,72,232]+[1,4,10]))
 pic=Image.fromarray(img).resize((280,280));dr=ImageDraw.Draw(pic,'RGBA')
 for theta in np.arange(8)*np.pi/4:
  v=np.array([np.cos(theta),np.sin(theta)])*1.4
  dr.line((140,140,*(140+v*95)),fill=(255,255,255,70))
  for t in range(10,100,10):
   xx,yy=140+t*v
   dr.ellipse((xx-1.6,yy-1.6,xx+1.6,yy+1.6),fill=(255,200,68,200) if t%20==0 else (220,220,220,150))
 dr.text((3,2),str(i),fill='white',stroke_width=2,stroke_fill='black',font=font)
 im.paste(pic,(280*(k%5),280*(k%10//5)))
 if k%10==9:im.save('rings%d.jpg'%(k//10),quality=94)
