from prepare import *
import polars as pl
from sainsc import LazyKDE
import io,tarfile,tifffile,time
from concurrent.futures import ProcessPoolExecutor
# No GPX3 targets are mapped until after abstention rules have been frozen
v=pd.read_csv('vpt.csv.gz')
configs={'default':(3,2.5,.4),'tutorial':(5,2.,.2)}
def run(s):
 path=Path(f'work/C{s}');bar=time.time()
 tar=tarfile.open(raw/f'GSE325587_CellLabels_slide{s}A.tar.gz')
 sign=dict(np.load(f'sig/{s}_1.npz'));genes=sign['genes'];J=list(genes).index('GPX3')
 assert np.all(sign['sig'][J]==0)
 for item in tar:
  if not item.name.endswith('.tif'):continue
  f=int(item.name.split('_F')[-1].split('.')[0]);key=f'{s}A_{f:03d}'
  if Path('controls/'+key+'.csv').exists():continue
  rng=np.random.default_rng(8081000+s*1000+f)
  mask=tifffile.imread(io.BytesIO(tar.extractfile(item).read()))
  a=np.fromfile(path/f'{f}.bin',dtype=dtype).view(np.recarray)
  a=a[a.g!=J]
  x=a.lx.astype(int);y=4255-a.ly.astype(int)
  xy=np.c_[x,y]*PX
  inp=pl.DataFrame(dict(x=xy[:,0],y=xy[:,1],gene=pl.Series(genes.tolist()).gather(a.g.astype('i4'))))
  sig=pd.DataFrame(sign['sig'],index=genes,columns=sign['ct']).loc[:,sign['n']>0]
  sig=sig.iloc[np.unique(a.g)];sig=sig.loc[:,(sig.sum(0)>0)]
  q=v[(v.pkg=='C'+str(s))&(v.fov==f)]
  # Uniform random original pixel, one per annotated segmented object, no RNA requirement
  cnt=np.bincount(mask.ravel());ids=q.id.values;ids=ids[(ids>0)&(ids<len(cnt))];ids=ids[cnt[ids]>0]
  # inverse sampling using a sorted list of mask pixels
  flat=mask.ravel();pos=np.flatnonzero(flat);lab=flat[pos];order=np.argsort(lab,kind='stable')
  sel=np.cumsum(cnt)[ids]-cnt[0]-cnt[ids]+(rng.random(len(ids))*cnt[ids]).astype(int)
  cy,cx=np.divmod(pos[order[sel]],4256);assert np.array_equal(mask[cy,cx],ids)
  del pos,order,lab,sel
  z=pd.DataFrame(dict(key=key,slide=s,donor=qc.loc[('C'+str(s),f),'sample'],id=ids,truth=pd.Index(sign['ct']).get_indexer(q.set_index('id').loc[ids,'cell_types_full']),x=cx,y=cy))
  assert z.truth.min()>=0
  for name,(size,bw,cut) in configs.items():
   b=LazyKDE.from_dataframe(inp,resolution=1000,binsize=size,n_threads=1)
   b.calculate_total_mRNA();b.gaussian_kernel(bw,unit='um');b.calculate_total_mRNA_KDE();b.filter_background(cut);b.assign_celltype(sig,log=True)
   lut=(np.arange(4256)*PX/size).astype('i4');width=lut.max()+1
   x0=lut[x].min();y0=lut[y].min()
   nx,ny=b.total_mRNA.shape
   assert np.array_equal(np.bincount((lut[y]-y0)*nx+lut[x]-x0,minlength=nx*ny),b.total_mRNA.T.ravel())
   ct=b.celltype_map.T.astype(int);lookup=pd.Index(sign['ct']).get_indexer(b.celltypes);assert min(lookup)>=0
   def full(mat,value,dtype):
    ar=np.full((width,width),value,dtype=dtype);ar[y0:y0+ny,x0:x0+nx]=mat;return ar
   pred=full(np.where(ct>=0,lookup[ct],-1),-1,'i1')
   sc=full(b.assignment_score.T,np.nan,'f4');sim=full(b.cosine_similarity.T,np.nan,'f4');low=full(b.background.T,True,bool)
   extarea=np.bincount(((lut[:,None]*width+lut)[mask==0]),minlength=width*width).reshape(width,width)
   assert extarea.sum()==np.sum(mask==0)
   np.savez_compressed(f'grids/{name}_{key}.npz',pred=pred,score=sc,cos=sim,low=low,area=extarea.astype('u2'),density=full(b.total_mRNA_KDE.T,0,'f4'),lut=lut.astype('u1'))
   for nm,im in [('raw',pred),('score',sc),('cos',sim),('low',low)]:
    z[name+'_'+nm]=im[lut[cy],lut[cx]]
  z.to_csv('controls/'+key+'.csv',index=False);print(key,len(z),round(time.time()-bar,2),flush=True)
if __name__=='__main__':
 for name in ['grids','controls']:Path(name).mkdir(exist_ok=True)
 with ProcessPoolExecutor(4) as ex:list(ex.map(run,[1,2,3,4]))
