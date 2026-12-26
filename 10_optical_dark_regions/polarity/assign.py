from field import *
from scipy.spatial import cKDTree
passing=read('screen.csv')
valid=np.zeros(616,bool);cent=np.zeros((616,2))
for r in passing:
 i=int(r['cid']);valid[i]=int(r['pass']);cent[i]=[4*int(r['x4'])+1.5,4*int(r['y4'])+1.5]
genes=[r["gene"] for r in read("panel.csv")];gp=genes.index("GPX3")
def process(f):
 a=dict(np.load('fields/'+f+'.npz'));xy=a['xy'];coord=a['near'];cid=a['cid'];z=a['z'];v=a['v']
 ok=a['vis']&a['pt']&valid[cid];good=np.where(ok)[0]
 if not len(good):return []
 ns=np.load('nuc/'+f+'.npz');ii=np.where((ns['n']>0)&(np.arange(len(xy))!=0))[0]
 tree=cKDTree(xy[ii])
 tx=np.fromfile(w/(f+'.bin'),dtype=[('x','<u2'),('y','<u2'),('code','u1'),('off','u1')]);genes0=np.fromfile(w/(f+'_ids.bin'),dtype='<u2')
 assert len(tx)==len(genes0) and np.array_equal(tx['code']==0,genes0==gp)
 pair=np.frombuffer(base64.b64decode(json.loads('['+(root/'TubuleStudio/data'/(f+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
 # both RNA and sampling grid, outside candidate and within 8 um of a kept anchor
 mask=np.zeros(z.shape,bool);mask[tuple((xy[good,::-1]//4).astype(int).T)]=True
 mask=(nd.distance_transform_edt(~mask)*h<8.9)&(z==0)&valid[coord]
 I=np.where(mask[tx['y']//4,tx['x']//4])[0];yy,xx=np.where(mask)
 x=np.r_[tx['x'][I],4*xx+2];y=np.r_[tx['y'][I],4*yy+2];g=np.r_[genes0[I],np.full(len(xx),-1)]
 lab=pair[np.searchsorted(pair[:,0],4256*y+x,side='right'),1].astype(int)
 assert np.array_equal(lab[:len(I)]==0,tx['off'][I]>0)
 pos=np.stack([x,y],1);d,j=tree.query(pos,k=2);d*=u
 close=ii[j[:,0]];gap=d[:,1]-d[:,0];rc=(y//4,x//4);p=coord[rc];edge=a['dist'][rc]/10
 def measure(owner):
  vec=pos-xy[owner];rad=np.linalg.norm(vec,axis=1)*u;cs=(vec*v[owner]).sum(1)*u/np.maximum(rad,1e-6)
  loc=pos-cent[p];nu=xy[owner]-cent[p]
  aligned=(loc*nu).sum(1)>.5*np.linalg.norm(loc,axis=1)*np.linalg.norm(nu,axis=1)
  use=ok[owner]&(cid[owner]==p)&(rad>0)&(rad<=8)&aligned
  J=np.where(use)[0]
  for frac in np.arange(1,20)/20:
   q=((pos[J]-frac*vec[J])//4).astype(int);use[J]&=z[q[:,1],q[:,0]]==0
  return use,cs,rad
 orig,oc,od=measure(lab);near,nc,ndist=measure(close);near&=gap>=1
 # unique ownership, no reassignment for covered but unusable cell in A
 Q=orig|near;assert not np.any(orig&(lab==0))
 out=dict(x=x,y=y,g=g,lab=lab,cid=p,off=(lab==0),n=close,near=near,orig=orig,oc=oc,od=od,nc=nc,nd=ndist,gap=gap,edge=edge,
          gapdist=np.where(lab==0,0,1),distN=a['d'][close],distO=a['d'][lab])
 np.savez_compressed('points/'+f+'.npz',**{k:v0[Q].astype('f4' if v0.dtype.kind=='f' else v0.dtype) for k,v0 in out.items()})
 return [[f,len(good),len(I),sum(orig&(g>=0)),sum(near&(g>=0)),sum(near&(lab==0)&(g>=0)),sum((lab>0)&(ns['n'][lab]==0)&(g>=0))]]
if __name__=='__main__':
 Path('points').mkdir(exist_ok=True)
 with ThreadPoolExecutor(4) as ex:res=[r for tt in ex.map(process,allf) for r in tt]
 with open('flow.csv','w') as o:
  writer=csv.writer(o);writer.writerow('fov pt_nuclei local_tx C B D covered_missing_nucleus'.split());writer.writerows(res)
