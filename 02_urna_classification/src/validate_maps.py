from maps import *
import polars as pl,sainsc,shapely as sh
from sainsc import LazyKDE
def check(p,k,bw,mid=False):
 f=fieldlist(p)[0];a,b,h,w,ins=prepare(p,f,k);m,ct=signature(p,'main',-1)
 x,y=xy(p,a)
 if p.startswith('H'):
  # independent crop around the first assigned reference row, padded on all sides, fixed global coordinates
  i=np.flatnonzero((a.g>0)&(a.g<ng[p])&(a.e==0))[0]
  if mid:
   assigned=np.flatnonzero((a.g>0)&(a.g<ng[p])&(a.e==0));i=assigned[len(assigned)//2]
  xx=max(0,int(x[i]/k)-70);yy=max(0,int(y[i]/k)-70);t=(x>=xx*k)&(x<(xx+140)*k)&(y>=yy*k)&(y<(yy+140)*k)
  x=x[t];y=y[t];a=a[t];w0=w;b=(b[t]//w-yy)*140+(b[t]%w-xx);h=w=140
  ins=ins.reshape(-1,w0)[yy:yy+140,xx:xx+140].ravel()
 else:xx=yy=0
 sim,fl,cnt,total,den,K,keep,avail,sig=compute(p,a,b,h,w,k,bw,m,check=True)
 names=np.array(genes(p));inp=pl.DataFrame(dict(x=x[keep],y=y[keep],gene=pl.Series(names.tolist()).gather(a.g[keep].astype('i4'))))
 # The raw Xenium coordinates are float32. Native float32 division can put points
 # just below a boundary in the next bin. Compare to exact floor using float64 inputs.
 native_bins=0;native_l1=0
 if p[0]=='H':
  native=LazyKDE.from_dataframe(inp,resolution=1000,binsize=k,n_threads=2);native.calculate_total_mRNA()
 inp=inp.with_columns(pl.col('x','y').cast(pl.Float64))
 q=LazyKDE.from_dataframe(inp,resolution=1000,binsize=k,n_threads=2)
 q.calculate_total_mRNA();q.gaussian_kernel(bw,unit='um');q.calculate_total_mRNA_KDE();q.filter_background(.4)
 tab=pd.DataFrame(m[avail],index=names[1:ng[p]][avail],columns=ct);q.assign_celltype(tab.loc[:,tab.sum()>0],log=True)
 ids=b[keep];x0=(ids%w).min();y0=(ids//w).min();nx,ny=q.total_mRNA.shape
 crop=lambda v:v.reshape(h,w)[y0:y0+ny,x0:x0+nx]
 if p[0]=='H':
  diff=native.total_mRNA.astype('i8')-q.total_mRNA.astype('i8');native_bins=int(np.count_nonzero(diff));native_l1=int(np.abs(diff).sum())
 assert np.array_equal(crop(total),q.total_mRNA.T)
 assert np.allclose(q.kernel,K,atol=1e-8)
 ok=crop(fl)==0
 err=abs(crop(sim)-q.cosine_similarity.T);bg=(~ok!=q.background.T).sum()
 log(p,k,bw,nx,ny,ok.sum(),np.nanmax(err),np.max(err[ok]),bg,np.max(np.abs(crop(den)-q.total_mRNA_KDE.T)))
 assert np.nanmax(err)<2e-5 and np.isfinite(err[ok]).all() and bg==0
 # Check ten real grids by direct real-valued weighted sum over genes
 direct=[];R=len(K)//2
 for i in np.flatnonzero(fl==0)[::max(1,(fl==0).sum()//10)][:10]:
  dx=b%w-i%w;dy=b//w-i//w;sel=keep&(abs(dx)<=R)&(abs(dy)<=R)
  v=np.log1p(np.bincount(a.g[sel]-1,weights=K[R+dy[sel],R+dx[sel]],minlength=len(m)))
  direct.append(abs(np.max((v/np.linalg.norm(v))@sig)-sim[i]))
 assert max(direct)<2e-5
 # Independently verify center membership and raw exterior overlay.
 ii=np.arange(w*h)[::7];cx=(ii%w+xx+.5)*k;cy=(ii//w+yy+.5)*k
 if p[0]=='H':
  po=np.load(root/p/'polys.npz');c=po['cuts'];v=po['xy'];polys=sh.polygons(sh.linearrings(v,indices=np.repeat(np.arange(len(c)-1),np.diff(c))))
  tree=sh.STRtree(polys);test=np.zeros(len(ii),bool);test[tree.query(sh.points(cx,cy),predicate='intersects')[0]]=1
  assert np.array_equal(a.e==1,a.c==0)
 else:
  mq=np.load(root/p/f'mask{f}.npz');hh,ww=mq['shape'];mask=np.unpackbits(mq['mask'],count=hh*ww).reshape(hh,ww)
  test=np.zeros(len(ii),bool);t=(cx<ww*PX)&(cy<hh*PX);test[t]=mask[(cy[t]/PX).astype(int),(cx[t]/PX).astype(int)]
  t=a.e!=2;assert np.array_equal(a.e[t]==0,mask[a.y[t].astype(int),a.x[t].astype(int)])
 assert np.array_equal(test,ins[ii])
 return dict(pkg=p,fov=f,k=k,sigma=bw,resolution_nm=q.resolution,shape_x=nx,shape_y=ny,x0=x0+xx,y0=y0+yy,all_bins=nx*ny,valid=ok.sum(),max_delta=np.nanmax(err),max_valid=np.max(err[ok]),background_mismatch=bg,manual_error=max(direct),mask_centers=len(ii),kernel_size=len(K),total_mismatch=0,version=sainsc.__version__,native_f32_discrepant_bins=native_bins,native_f32_L1=native_l1)
if __name__=='__main__':
 rows=[]
 for k,bw in [(3,2.5),(3,2),(5,2),(5,2.5)]:
  for p in ['C1','E1','W1','H1']:
   rows.append(check(p,k,bw));pd.DataFrame(rows).to_csv('qc/Sainsc_validation.csv',index=False)
 pd.DataFrame([check('H1',3,2.5,True)]).to_csv('qc/Sainsc_H1_middle.csv',index=False)
