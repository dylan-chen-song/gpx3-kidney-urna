"""Build matched comparison crops. Run from data folder with project root as argument."""
from pathlib import Path
import numpy as np,json,csv,base64,sys,io
from PIL import Image,ImageDraw,ImageFont,ImageFilter
root=Path(sys.argv[1]);reg=list(csv.DictReader(open('regions.csv')))
new='--mesmer' in sys.argv;folder=Path('review' if new else 'original');folder.mkdir(exist_ok=True)
def font(n):return ImageFont.truetype('/System/Library/Fonts/Hiragino Sans GB.ttc',n,index=1)
def text(im,x,y,s,n,c='#dce5eb'):
 ImageDraw.Draw(im).text((x,y),s,font=font(n),anchor='lm',fill=c)
def palette(g,b):
 def norm(a,k):
  l,h=np.percentile(a[::3,::3],[1,k]);return np.arcsinh(np.clip((a.astype('f')-l)/(h-l),0,1)*4.0)/np.arcsinh(4)
 G=norm(g,99.6);B=norm(b,99.8)
 return G,B
def asimg(v):return Image.fromarray(np.uint8(np.clip(v,0,255)))
def blend(a,m,c):
 b=a.copy();z=m>0;e=np.zeros_like(z)
 e[1:]|=m[1:]!=m[:-1];e[:,1:]|=m[:,1:]!=m[:,:-1]
 e=np.array(Image.fromarray(e.astype('uint8')*255).filter(ImageFilter.MaxFilter(3)))>0
 b[z]=.77*b[z]+.23*np.asarray(c)
 b[e]=c
 return asimg(b)
def enc(im):
 f=io.BytesIO();im.save(f,format='JPEG',quality=92,subsampling=0);return 'data:image/jpeg;base64,'+base64.b64encode(f.getvalue()).decode()
def ann(r):
 key=r['FOV'];j=r['id'];d=np.load('source/'+key+'.npz');L=960 if j.startswith('T') else 544
 x=int(np.clip(int(r['center_x'])-L//2,0,4256-L));y=int(np.clip(int(r['center_y'])-L//2,0,4256-L));sl=np.s_[y:y+L,x:x+L]
 G,B=palette(d['g'],d['b']);G=G[sl];B=B[sl]
 raw=G[:,:,None]*[179,230,201]+B[:,:,None]*[74,72,232]+[1,4,10]
 pair=np.frombuffer(base64.b64decode(json.loads('['+(root/'TubuleStudio/data'/(key+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
 m=pair[np.searchsorted(pair[:,0],(y+np.arange(L)[:,None])*4256+x+np.arange(L),side='right'),1]
 ims=[asimg(raw),blend(raw,m,[44,199,252])]
 if new:
  cells=np.load('labels/'+key+'.npy');assert cells.shape==(1024,1024)
  z=cells[((np.arange(L)+y+.5)*1024/4256).astype(int)[:,None],((np.arange(L)+x+.5)*1024/4256).astype(int)]
  ims.append(blend(raw,z,[255,175,59]))
  diff=raw.copy()*.84
  for a,c in [((z>0)&(m==0),[255,158,37]),((z==0)&(m>0),[32,182,240])]:
   diff[a]=.27*raw[a]+.73*np.array(c)
  ims.append(asimg(diff))
 ims.append(asimg(G[:,:,None]*np.array([255]*3)))
 for im in ims:
  dr=ImageDraw.Draw(im);P=round(10/.120280945)
  dr.line((19,L-21,19+P,L-21),fill='black',width=9);dr.line((19,L-21,19+P,L-21),fill='white',width=5)
  dr.text((18,L-33),'10 μm',anchor='ls',fill='white',font=font(19),stroke_width=2,stroke_fill='black')
 ims=[im.resize((min(768,L),)*2,Image.Resampling.LANCZOS) for im in ims]
 for k,im in enumerate(ims):im.save(folder/f'{j}_{k}.jpg',quality=94,subsampling=0)
 return dict(id=j,f=key,sample=r['sample'],x=x,y=y,L=L,data=[enc(i) for i in ims])
if __name__=='__main__':
 out=[]
 for r in reg:
  out.append(ann(r));print(r['id'],flush=True)
 (folder/'data.json').write_text(json.dumps(out,separators=(',',':')))
