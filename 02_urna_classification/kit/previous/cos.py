from prepare import *
from check import fill
import tarfile,io,tifffile
from PIL import Image,ImageDraw
def raster(p,a):
 xy=p[['x_local_px','y_local_px']].values
 w,h=np.ceil(xy.max(axis=0)).astype(int)+1
 if max(xy.max(),a.lx.max(),a.ly.max())<=4256:w=h=4256
 assert 0<w<10000 and 0<h<10000
 img=Image.new('I',(w,h),0);dr=ImageDraw.Draw(img)
 for j,ix in p.groupby('cellID',sort=False).indices.items():
  if len(ix)>=3:dr.polygon(xy[ix].astype(float).ravel().tolist(),fill=int(j))
 return np.array(img,dtype='i4',order='C')
def run(pkg):
 src=Path('work')/pkg;fr=files[files.pkg==pkg];z=np.load(src/'info.npz')
 gnames=z['genes'];J=int(z['J']);ref=z['ref']
 m=labels(pkg);cal=pkg[0]=='C';wash=pkg=='W1'
 name=fr.name.iloc[0]
 if cal:ref=np.load(src/'vendor_ref.npy')
 r=pd.read_csv('ref/gene_package_core_counts_corrected.csv')
 expected=r[r.pkg==name].set_index('target').loc[gnames].outside_n.values
 fovlist=sorted(qc.loc[pkg].index)
 if cal:
  tar=tarfile.open(raw/fr.filename.iloc[1]);images={Path(p.name).name:p for p in tar if p.isfile()}
 else:
  poly=pd.read_csv(raw/fr.filename.iloc[1],usecols=['fov','cellID','x_local_px','y_local_px'],dtype={'x_local_px':'f4','y_local_px':'f4'})
  po=poly.groupby('fov').indices
  o=pd.read_csv('ref/frozen_offset_per_FOV_threshold_audit.csv');o=o[o.package_stem==fr.filename.iloc[0].split('_tx_file')[0]].set_index('fov')
  assert set(o.index)==set(fovlist)
 # Uniformly draw up to 300 annotated PT cells before the 20-molecule filter (as in v3).
 rng=np.random.default_rng(0)
 sel=m[(m.vendor if cal else m.pt)==1].sort_values(['fov','id'])
 chosen=sel.iloc[rng.choice(len(sel),min(300,len(sel)),replace=False)]
 results=[];sums=np.zeros(len(gnames),'i8');alls=[];orig=[]
 for f in fovlist:
  a=np.fromfile(src/f'{f}.bin',dtype=dtype).view(np.recarray)
  if wash:
   # validated even full-row counts in archived SPRAWL analysis. Preserve half the multiplicity.
   order=np.lexsort((a.id,a.g,a.lx,a.ly,a.x,a.y));assert np.array_equal(a[order[::2]],a[order[1::2]])
   a=a[np.sort(order[::2])]
  if cal:
   mask=tifffile.imread(io.BytesIO(tar.extractfile(images[f'CellLabels_F{f:03d}.tif']).read())).astype('i4')
   col=a.lx.astype(int);row=4255-a.ly.astype(int)
  else:
   mask=raster(poly.iloc[po[f]],a)
   col=np.floor(a.lx+int(o.loc[f,'dx'])).astype(int);row=np.floor(a.ly+int(o.loc[f,'dy'])).astype(int)
  h,w=mask.shape
  valid=(col>=0)&(col<w)&(row>=0)&(row<h)
  ext=np.ones(len(a),bool);ext[valid]=mask[row[valid],col[valid]]==0
  sums+=np.bincount(a.g[ext],minlength=len(ref))
  q=m[m.fov==f];mx=int(max(mask.max(),q.id.max(),a.id.max()))+1
  assert mx<100000
  pt=np.zeros(mx,bool);pt[q.id]=q.pt.astype(bool)
  vt=pt.copy()
  if cal:vt[q.id]=q.vendor.astype(bool)
  outside=(mask==0)
  fill(mask)
  i=np.flatnonzero(ext&valid);nearid=mask[row[i],col[i]]
  k=(col[i]*PX//64).astype(int)*10000+(row[i]*PX//64).astype(int)
  gp=a.g[i]==J
  res=near(k,gp,pt[nearid]);res.update(pkg=pkg,fov=f,sample=qc.loc[(pkg,f),'sample'],oob_gp=int(((~valid)&(a.g==J)).sum()),raw_GP=int((a.g==J).sum()),oob_bio=int((~valid).sum()))
  if cal:res.update({'vendor_'+key:val for key,val in near(k,gp,vt[nearid]).items()})
  del mask
  # Keep the Results 1 geometric exterior including OOB for A; also export an in-grid sensitivity.
  e=np.flatnonzero(ext);kk=(a.x[e]//64).astype('i8')*100000+(a.y[e]//64).astype('i8')
  A,B=pairs(kk,a.g[e]==J,rng);A=e[A];B=e[B]
  target=e[a.g[e]==J];P=np.flatnonzero(vt[a.id]&(a.g!=J))
  C=rng.choice(P,min(len(target),len(P)),replace=False)
  idx=np.r_[target,B,C];t=a[a.g!=J];tree=cKDTree(np.c_[t.x,t.y])
  vals=metric(tree,t.g,np.c_[a.x[idx],a.y[idx]],np.where(a.g[idx]==J,-1,a.g[idx]),ref)
  va,vb,vc=np.split(vals,[len(target),len(target)+len(B)])
  # Map global um to geometric canvas with a rigid shift. Translation is only used within the source FOV.
  sx=a.x/PX-col;sy=a.y/PX-(h-1-row if cal else row)
  # E/W axes verify y sign from global-local covariance. Use local frame for injected clouds.
  ss=1 if np.corrcoef(a.y,row)[0,1]>0 else -1
  offsets=np.c_[a.x/PX-col,a.y/PX-ss*row]
  spread=np.ptp(offsets,axis=0)
  res.update(xspan=spread[0],yspan=spread[1],ysign=ss)
  sim=[]
  # exact pixel coordinates for E/W. C local x,y stored floored; recover integer origin from lower bound only for simulation below.
  if cal:
   ox,oy=np.min(sx),np.min(sy)
  else:
   ox=np.median(a.x/PX-a.lx)-int(o.loc[f,'dx'])
   oy=np.median(a.y/PX-ss*a.ly)-ss*int(o.loc[f,'dy'])
  for cid in chosen[chosen.fov==f].id:
   u=a[(a.id==cid)&(a.g!=J)]
   if len(u)<20 or max(spread)>1.1:continue
   xy=np.c_[u.x,u.y];delta=xy-xy.mean(axis=0)
   uv=delta/PX*[1,-1 if cal else ss];lo=-uv.min(0);hi=np.array([w,h])-uv.max(0)
   if np.any(lo>=hi):continue
   for _ in range(20000):
    x,y=lo+(hi-lo)*rng.random(2)
    if outside[h-1-int(y) if cal else int(y),int(x)]:break
   else:continue
   moved=delta+np.array([ox+x,oy+(y if cal else ss*y)])*PX
   # include only neighbours within 5um of translated cloud and the cloud itself
   inds=tree.query_ball_point(moved.mean(0),np.linalg.norm(delta,axis=1).max()+5.000001)
   sim.append(metric(cKDTree(np.vstack([tree.data[inds],moved])),np.r_[t.g[inds],u.g],moved,u.g,ref))
  vs=np.vstack(sim) if sim else np.empty((0,2))
  res['sim_cells']=len(sim);d=dict(A=va,matchedA=va[np.searchsorted(target,A)],B=vb,C=vc,S=vs,inGrid=va[valid[target]])
  res.update(stats(**d));results.append(res);alls.append(d)
  if len(results)%15==1:print(pkg,f,res['T'],res['xspan'],res['yspan'],res['A_mean'],res['sim_cells'],flush=True)
 if cal:tar.close()
 check=pd.DataFrame(dict(gene=gnames,orig=expected,rerun=sums*(2 if wash else 1)))
 check.to_csv('out/'+pkg+'_check.csv',index=False)
 print(pkg,'mismatches',sum(check.orig!=check.rerun),check[check.gene=='GPX3'].values,flush=True)
 pd.DataFrame(results).to_csv('out/'+pkg+'_fields.csv',index=False)
 row=stats(**{k:np.vstack([d[k] for d in alls]) for k in alls[0]});row.update(pkg=pkg,sim_cells=sum(r['sim_cells'] for r in results))
 pd.DataFrame([row]).to_csv('out/'+pkg+'.csv',index=False)
if __name__=='__main__':
 for pkg in sys.argv[1:]:run(pkg)
