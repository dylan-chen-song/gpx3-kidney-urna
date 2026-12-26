from pathlib import Path
import numpy as np,json,csv,base64,sys
from PIL import Image,ImageDraw,ImageFilter
root=Path(sys.argv[1]);w=Path(sys.argv[2])
rows=[];points={}
for r in csv.DictReader(open('regions.csv')):
 f=r['FOV'];j=r['id'];L=960
 x=int(np.clip(int(r['center_x'])-L//2,0,4256-L));y=int(np.clip(int(r['center_y'])-L//2,0,4256-L))
 a=np.arange(L)+x;b=np.arange(L)+y
 pair=np.frombuffer(base64.b64decode(json.loads('['+(root/'TubuleStudio/data'/(f+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
 old=pair[np.searchsorted(pair[:,0],b[:,None]*4256+a,side='right'),1]>0
 z=np.load('labels/'+f+'.npy')
 new=z[((b+.5)*1024/4256).astype(int)[:,None],((a+.5)*1024/4256).astype(int)]>0
 area=np.load('zones/'+f+'.npy')
 zone=area[b[:,None]//4,a//4]
 for val in [1,2,3]:assert (zone==val).sum()==(area==val).sum()*16
 t=np.fromfile(w/(f+'.bin'),dtype=[('x','<u2'),('y','<u2'),('code','u1'),('off','u1')]);t=t[t['code']==0];tx=t['x'].astype(int)-x;ty=t['y'].astype(int)-y
 sel=(tx>=0)&(tx<L)&(ty>=0)&(ty<L);tx=tx[sel];ty=ty[sel];assert np.array_equal(old[ty,tx],t['off'][sel]==0)
 points[j]=np.stack([tx,ty,old[ty,tx],new[ty,tx]],axis=1).astype(int).tolist()
 q=dict(**r)
 for name,roi in [('ring',zone==3),('dark',np.isin(zone,[1,2])),('core',zone==2)]:
  q[name+'_um2']=round(roi.sum()*.120280945**2,2)
  for key,m in [('old',old),('mesmer',new),('gain',new&~old),('loss',old&~new),('change',new.astype(int)-old.astype(int))]:
   q[name+'_'+key]=round(m[roi].mean()*100,2)
 rows.append(q)
with open('areas.csv','w') as fp:
 o=csv.DictWriter(fp,fieldnames=list(rows[0]));o.writeheader();o.writerows(rows)
Path('points.json').write_text(json.dumps(points))
