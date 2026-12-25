from base import *
import pyarrow as pa,pyarrow.parquet as pq,pyarrow.compute as pc,shapely as sh
def unpack(path,d):
 target=d/path.stem
 if not target.exists():
  with gzip.open(path,'rb') as a,open(str(target)+'.tmp','wb') as b:shutil.copyfileobj(a,b,4194304)
  P(str(target)+'.tmp').replace(target)
 return target
def do(p):
 d=root/p;d.mkdir(exist_ok=True)
 if (d/'ready').exists():return
 unit=pkgunit[p];g=gs[gs.slide==unit].set_index('name')
 names=[cfg['target']]+sorted(set(g.index)-{cfg['target']})+sorted(probes[probes.unit==unit].target)
 (d/'names').write_text('\n'.join(names)+'\n')
 b=pq.read_table(unpack(src(p,'boundaries'),d)).to_pandas()
 ci,idx=pd.factorize(b.cell_id,sort=False);idx=pd.Index(idx)
 assert np.all(np.diff(ci)>=0) and 'UNASSIGNED' not in idx
 coords=b[['vertex_x','vertex_y']].values.copy(order='C'); cuts=np.r_[0,np.flatnonzero(np.diff(ci))+1,len(ci)].astype('i4')
 np.savez(d/'polys.npz',xy=coords,cuts=cuts);pd.DataFrame({'cell_id':idx}).to_parquet(d/'cells.parquet')
 del b,ci
 log(p,'boundaries',len(idx),coords.min(0),coords.max(0))
 t=pq.ParquetFile(unpack(src(p,'transcripts'),d))
 a=np.lib.format.open_memmap(d/'temp.npy','w+',dtype=dt,shape=(t.metadata.num_rows,)).view(np.recarray)
 offset=0;start=0;rawgp=0;rawneg=np.zeros(20,dtype=int)
 ci=pa.array(idx);gi=pa.array(names)
 for rb in t.iter_batches(batch_size=500000,columns=['feature_name','cell_id','x_location','y_location','qv']):
  gene,cell,x,y,qv=rb.columns
  u=pc.index_in(gene,value_set=gi).fill_null(-1).to_numpy()
  rawgp+=int((u==0).sum());rawneg+=np.bincount(u[u>=480]-480,minlength=20)
  keep=(u>=0)&(qv.to_numpy()>=cfg['min_qv']);n=keep.sum()
  z=a[offset:offset+n];z.g=u[keep];z.row=np.flatnonzero(keep)+start+1;z.fold=fold(p,z.row)
  z.x=x.to_numpy()[keep];z.y=y.to_numpy()[keep]
  assert np.array_equal(z.x,x.to_numpy()[keep]) and np.array_equal(z.y,y.to_numpy()[keep])
  z.c=pc.index_in(cell,value_set=ci).fill_null(-1).to_numpy()[keep]+1;z.e=(z.c==0)
  assert np.array_equal(z.e,pc.equal(cell,'UNASSIGNED').to_numpy(zero_copy_only=False)[keep])
  offset+=n;start+=len(rb)
 del z,a
 with open(d/'temp.npy','r+b') as ff:
  v=np.lib.format.read_magic(ff);shape,order,dtype=np.lib.format.read_array_header_1_0(ff);pos=ff.tell();ff.seek(0);np.lib.format.write_array_header_1_0(ff,dict(descr=dt.descr,fortran_order=False,shape=(int(offset),)));assert ff.tell()==pos;ff.truncate(pos+offset*dt.itemsize)
 (d/'temp.npy').replace(d/'0.npy');a=get(p,0)
 assert np.array_equal(np.bincount(a.g,minlength=500)[:480],g.loc[names[:480]].qv20_total_n)
 assert np.array_equal(np.bincount(a.g[a.e>0],minlength=500)[:480],g.loc[names[:480]].qv20_outside_n)
 log(p,'read',len(a),rawgp)
 counts(p,0,a,a.c,len(idx))
 save(d/'rawqc.npz',total=start,rawgp=rawgp,rawneg=rawneg)
 polys=sh.polygons(sh.linearrings(coords,indices=np.repeat(np.arange(len(idx)),np.diff(cuts))))
 tree=sh.STRtree(polys);ext=np.flatnonzero(a.e)
 inside=np.zeros(len(ext),bool)
 for j in range(0,len(ext),100000):
  z=a[ext[j:j+100000]]
  ii,jj=tree.query(sh.points(z.x,z.y),predicate='intersects');inside[j+ii]=True
 save(d/'inside.npz',row=a.row[ext[inside]],n=inside.sum(),gp=(a.g[ext[inside]]==0).sum())
 log(p,'done',len(a),len(ext),inside.sum())
 (d/'ready').touch()
if __name__=='__main__':
 for p in sys.argv[1:]:do(p)
