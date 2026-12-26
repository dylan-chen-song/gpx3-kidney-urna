import pandas as pd,numpy as np,os
from pathlib import Path
W=Path(os.environ['W'])/'gdata'
s=pd.read_csv('screen.csv').set_index('cid')
rays={int(r[0]):np.array([q.split(':') for q in r[1:]],float) for line in open('ray.txt') if (r:=line.split())}
z=[];q=[];walls=[]
for f in pd.read_csv('flow.csv').fov:
 d=pd.DataFrame(dict(np.load('points/'+f+'.npz')))
 d['prior']=s.loc[d.cid,'prior_fov'].notna().values
 d['sel']=d.cid.isin(rays)
 d['strict']=s.loc[d.cid,'fraction'].values>=.8
 dd=dict(np.load('fields/'+f+'.npz'))
 d['ctrx']=s.loc[d.cid,'x4'].values*4+1.5;d['ctry']=s.loc[d.cid,'y4'].values*4+1.5
 d['a']=d.orig|(d.near&d.off);d['co']=np.where(d.orig,d.oc,d.nc)
 d['ro']=np.where(d.orig,d.od,d.nd);d['anchor']=np.where(d.orig,d.lab,d.n)
 d['cn']=np.where(d.orig,d.distO,d.distN)
 d['nuc']=dd['pt'][d.lab]
 d['toctr']=0.
 dx=d.x-dd['xy'][d.anchor,0];dy=d.y-dd['xy'][d.anchor,1];ux=d.ctrx-dd['xy'][d.anchor,0];uy=d.ctry-dd['xy'][d.anchor,1]
 d['toctr']=(dx*ux+dy*uy)/np.maximum(.00001,np.hypot(dx,dy)*np.hypot(ux,uy))
 keep='g cid lab n orig near off gap edge prior sel strict a co ro anchor cn toctr nc nd x y'.split()
 z.append(d[keep])
 if not d.sel.any():continue
 tx=np.fromfile(W/(f+'.bin'),dtype=[('x','<u2'),('y','<u2'),('code','u1'),('off','u1')])
 gene=np.fromfile(W/(f+'_ids.bin'),dtype='<u2')
 for i in d.loc[d.sel,'cid'].unique():
  r=s.loc[i];x=int(r.x4);y=int(r.y4)
  J=np.where((abs(tx['x'].astype(int)-4*x)<400)&(abs(tx['y'].astype(int)-4*y)<400))[0]
  xx,yy=np.meshgrid(np.arange(x-99,x+100)*4+2,np.arange(y-99,y+100)*4+2)
  X=np.r_[tx['x'][J],xx.ravel()];Y=np.r_[tx['y'][J],yy.ravel()]
  G=np.r_[gene[J],np.full(xx.size,-1)];off=np.r_[tx['off'][J],np.full(xx.size,-1)]
  ax=(X-4*x-1.5)/4;ay=(Y-4*y-1.5)/4
  theta=np.arctan2(ay,ax)*4/np.pi;sec=np.floor(theta+.5).astype(int)%8;ang=np.abs(theta-np.round(theta))
  inner,outer=rays[i][sec].T;rad=np.hypot(ax,ay)
  ok=(outer>inner)&(ang<.30)&(rad>=inner-3)&(rad<=outer+3)
  walls.append(pd.DataFrame(dict(cid=i,sec=sec[ok],rad=rad[ok],inner=inner[ok],outer=outer[ok],g=G[ok],off=off[ok],x=X[ok],y=Y[ok],f=f)))
d=pd.concat(z,ignore_index=True);d.to_csv("anchors.csv.gz",index=False,float_format='%.6f')
r=pd.concat(walls,ignore_index=True)
# exclude xy coordinates in overlapping sampling sectors of distinct candidates
p=r.groupby(['f','x','y']).cid.transform('nunique')>1
print('overlapping',p.sum(),'regions',len(r.cid.unique()))
r[~p].to_csv('sectors.csv.gz',index=False,float_format='%.6f')
