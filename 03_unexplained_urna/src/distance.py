from train import *
from scipy.spatial import cKDTree
import pyarrow.parquet as pq
proj=P(os.getenv('PROJECT','data/Project'))
base=root.parent
def read_centers(p):
 if p.startswith('H'):
  fn=proj/'Hamburg/raw'/src(p,'transcripts').name.replace('transcripts','cells')
  t=pq.read_table(io.BytesIO(gzip.open(fn).read()),columns=['cell_id','x_centroid','y_centroid']).to_pandas().set_index('cell_id')
  m=pd.read_parquet(root/p/'cells.parquet');assert t.index.is_unique
  v=t.reindex(m.cell_id).values;assert np.isfinite(v).all()
  return {0:v.astype('f8')},fn
 fn=next((proj/'gpx3_spatial_data').glob('*/'+src(p,'tx_file').name.replace('tx_file','metadata_file')))
 t=pd.read_csv(fn,usecols=['fov','cell_ID','CenterX_local_px','CenterY_local_px'])
 assert not t.duplicated(['fov','cell_ID']).any()
 reg=pd.read_csv(base/'qc'/f'{p}_registration.csv').set_index('fov');ans={}
 for f,u in t.groupby('fov'):
  if f not in reg.index:continue
  x=u.CenterX_local_px.values;y=u.CenterY_local_px.values
  if p[0]=='C':y=4255-y
  else:x=x+reg.at[f,'dx'];y=y+reg.at[f,'dy']
  n=sp.load_npz(root/p/f'cell{f}.npz').shape[0];z=np.full((n,2),np.nan);ii=u.cell_ID.to_numpy(dtype=int)-1
  ok=(ii>=0)&(ii<n);z[ii[ok]]=np.column_stack([x,y])[ok]*PX;ans[f]=z
 if p=='W1':
  import shapely as sh
  poly=src(p,'polygons') if src(p,'polygons').is_file() else next((proj/'gpx3_spatial_data').glob('*/'+src(p,'polygons').name))
  df=pd.read_csv(poly,usecols=['fov','cellID','x_local_px','y_local_px'])
  added=[]
  for f,t in df.groupby('fov'):
   if f not in ans:continue
   z=ans[f];ii=np.flatnonzero(np.isnan(z[:,0]))+1
   for j,cell in t[t.cellID.isin(ii)].groupby('cellID'):
    if len(cell)<3:continue
    c=sh.Polygon(cell[['x_local_px','y_local_px']].values).centroid
    if not c.is_empty:
     z[j-1]=[c.x*PX,c.y*PX];added.append([f,j,c.x,c.y])
  pd.DataFrame(added,columns=['fov','cell_id','x_px','y_px']).to_csv('qc/W1_polygon_fallback.csv',index=False)
 return ans,fn
def work(p):
 dest=P('intermediate')/p;dest.mkdir(exist_ok=True);meta=dest/'centroids.csv'
 if meta.exists():return
 centers,fn=read_centers(p);hh=digest(fn);rows=[]
 for f in fieldlist(p):
  q=dest/f'dist{f}.npz';a=get(p,f);G=ng[p];c=centers[f]
  X=cells(p,f).tocsc();X.sort_indices();assert len(c)==X.shape[0]
  good=np.isfinite(c).all(1);m=a[(a.c>0)&(a.g<G)][::29]
  dev=np.linalg.norm(np.column_stack(xy(p,m))-c[m.c-1],axis=1)
  ext=a[(a.e>0)&(a.g<G)];xx=np.column_stack(xy(p,ext)).astype('f8');order=np.argsort(ext.g,kind='stable')
  cuts=np.r_[0,np.bincount(ext.g,minlength=G).cumsum()];dd=np.full(len(ext),np.nan);srcid=np.zeros(len(ext),'i4')
  for j in range(G):
   ix=order[cuts[j]:cuts[j+1]];ids=X.indices[X.indptr[j]:X.indptr[j+1]];ids=ids[good[ids]]
   if not len(ix) or not len(ids):continue
   tree=cKDTree(c[ids]);dist,ii=tree.query(xx[ix],k=1)
   dd[ix]=dist;srcid[ix]=ids[ii]+1
   if j==0 and f==fieldlist(p)[0]:
    for z in ix[:10]:assert abs(np.linalg.norm(c[ids]-xx[z],axis=1).min()-dd[z])<1e-7
  save(q,row=ext.row,g=ext.g,distance=dd,source_id=srcid,centers=c)
  rows.append(dict(pkg=p,fov=f,metadata=fn.name,sha256=hh,centers=good.sum(),expressing_missing_center=np.sum((~good)&(X.getnnz(axis=1)>0)),assigned_median_um=np.nanmedian(dev),assigned_p95_um=np.nanpercentile(dev,95),exterior=len(ext),no_source=np.isnan(dd).sum(),gp_no_source=np.isnan(dd[ext.g==0]).sum()))
 pd.DataFrame(rows).to_csv(meta,index=False);log(p,'distances done',sum(x['exterior'] for x in rows))
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(2) as pool:list(pool.map(work,pkgs))
 pd.concat([pd.read_csv('intermediate/'+p+'/centroids.csv') for p in pkgs]).to_csv('qc/centroids.csv',index=False)
