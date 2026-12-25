from metrics import *
import shapely as sh,sys,tempfile,shutil,gzip,pyarrow.parquet as pq
def decompress(f,d):
 p=Path(d)/f.stem
 with gzip.open(f,'rb') as a,p.open('wb') as b:shutil.copyfileobj(a,b,4*1024**2)
 return p
def run(pkg,tmp):
 fr=files.query('pkg==@pkg');gsm=fr.name.iloc[0]
 genes=pd.read_csv('ref/gene_slides.csv').query('gsm==@gsm and feature_type=="Gene Expression"').set_index('name')
 G=genes.index;J=G.get_loc('GPX3');assert len(G)==480
 find=lambda k:raw/next(n for n in fr.filename if k in n)
 p=pq.ParquetFile(decompress(find('boundaries'),tmp))
 b=p.read().to_pandas();idx=pd.Index(b.cell_id.unique());ix=idx.get_indexer(b.cell_id)
 assert np.all(np.diff(ix)>=0) and 'UNASSIGNED' not in idx
 pol=sh.polygons(sh.linearrings(b[['vertex_x','vertex_y']].to_numpy(),indices=ix))
 assert len(pol)==len(idx)
 st=sh.STRtree(pol);del b,ix,p
 p=pq.ParquetFile(decompress(find('transcripts'),tmp))
 dt=[('x','f4'),('y','f4'),('g','i2'),('c','i4')]
 a=np.empty(int(genes.qv20_total_n.sum()),dtype=dt).view(np.recarray);off=0
 for rb in p.iter_batches(batch_size=400000,columns=['feature_name','cell_id','x_location','y_location','qv']):
  z=rb.to_pandas();g=G.get_indexer(z.feature_name);m=(z.qv.values>=20)&(g>=0)
  z=z.loc[m];u=a[off:off+len(z)];u.x=z.x_location;u.y=z.y_location;u.g=g[m];u.c=idx.get_indexer(z.cell_id)
  assert (z.x_location.values==u.x).all() and (z.y_location.values==u.y).all()
  assert np.array_equal(u.c<0,z.cell_id.values=='UNASSIGNED')
  off+=len(z)
 assert off==len(a) and np.array_equal(np.bincount(a.g,minlength=len(G)),genes.qv20_total_n)
 ext=np.flatnonzero(a.c<0);e=a[ext]
 assert np.array_equal(np.bincount(e.g,minlength=len(G)),genes.qv20_outside_n)
 pt=np.zeros(len(idx)+1,'i1')
 for marker in ['LRP2','SLC5A2','SLC5A12']:pt[np.unique(a.c[a.g==G.get_loc(marker)])]+=1
 pt=pt>=2;pt[-1]=False
 print(pkg,'PT-like',pt.sum(),'ext',len(e),flush=True)
 key=(e.x//64).astype('int64')*100000+(e.y//64).astype('int64');gp=e.g==J
 # deterministic tie by earliest polygon in export
 sel=np.isin(key,np.unique(key[gp]));pts=sh.points(e.x[sel],e.y[sel])
 (ii,jj),dd=st.query_nearest(pts,return_distance=True);order=np.lexsort((jj,ii))
 pick=order[np.r_[True,np.diff(ii[order])!=0]];assert len(pick)==len(pts)
 res=near(key[sel],gp[sel],pt[jj[pick]])
 res.update(pkg=pkg,run=genes.run.iloc[0],pt_cells=int(pt.sum()),nearest_ties_extra=len(ii)-len(pick),inside_any_polygon=int((dd[pick]==0).sum()),queries=len(pts))
 del pts,st,pol
 rng=np.random.default_rng(0)
 A,B=pairs(key,gp,rng);A=ext[A];B=ext[B]
 P=np.flatnonzero(pt[a.c]&(a.g!=J));ref=np.bincount(a.g[P],minlength=len(G)).astype(float);ref/=np.linalg.norm(ref)
 C=rng.choice(P,size=int(gp.sum()),replace=False);del P
 inds=np.concatenate([ext[gp],B,C]);q=a[inds];m=np.empty((len(q),2))
 # x stripes with 5um halo preserve all 2D neighbours across tile boundaries
 for k in np.unique(q.x//512):
  s=(q.x>=512*k)&(q.x<512*k+512);t=a[(a.x>=512*k-5)&(a.x<=512*k+517)&(a.g!=J)]
  m[s]=metric(cKDTree(np.c_[t.x,t.y]),t.g,np.c_[q.x[s],q.y[s]],np.where(q.g[s]==J,-1,q.g[s]),ref)
 allA,b,c=np.split(m,[gp.sum(),gp.sum()+len(B)])
 res.update(stats(A=allA,matchedA=allA[np.searchsorted(ext[gp],A)],B=b,C=c))
 print(res,flush=True);pd.DataFrame([res]).to_csv('out/'+pkg+'.csv',index=False)
if __name__=='__main__':
 for pkg in sys.argv[1:]:
  with tempfile.TemporaryDirectory(dir='work') as tmp:run(pkg,tmp)
