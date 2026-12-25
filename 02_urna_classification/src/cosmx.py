from base import *
from PIL import Image,ImageDraw
import tarfile
def labels():
 m=pd.read_csv(raw/'GSE325587_processed_metadata.csv.gz',usecols=['cell_ID','fovAnnotation','cell_types_full'])
 m[['pkg','fov','id']]=m.cell_ID.str.split('_',expand=True).iloc[:,1:];m.pkg='C'+m.pkg;m[['fov','id']]=m[['fov','id']].astype(int)
 m=m.rename(columns={'cell_types_full':'sub'})
 m=m.merge(qc[['pkg','fov','sample']],on=['pkg','fov'],validate='m:1',how='left')
 assert m['sub'].nunique()==33 and m['sample'].notna().all()
 m.groupby(['pkg','fov','sample','fovAnnotation'],dropna=False).size().to_csv('qc/Calgary_aliases.csv')
 for p,x in pd.concat([m]+[pd.read_csv('inputs/'+s+'.csv') for s in 'EW']).groupby('pkg'):
  assert not x.duplicated(['fov','id']).any()
  x[['fov','id','sub','sample']].to_parquet(root/p/'labels.parquet',index=False)
def masks(p):
 if p[0]=='C':
  with tarfile.open(src(p,'CellLabels'),'r|gz') as t:
   for m in t:
    if m.name.endswith('.tif'):yield int(m.name.split('_F')[-1].split('.')[0]),np.asarray(Image.open(io.BytesIO(t.extractfile(m).read())))>0,0,0
 else:
  stem=src(p,'_tx_file').name.split('_tx_file')[0]
  o=ref('frozen_offset_per_FOV_threshold_audit');o=o[o.package_stem==stem].set_index('fov')
  dims=pd.read_csv('inputs/per_FOV_stats_'+stem+'.csv').set_index('fov')
  poly=pd.read_csv(src(p,'polygons'),usecols=['fov','cellID','x_local_px','y_local_px'],dtype={'x_local_px':'f4','y_local_px':'f4'})
  for f,z in poly.groupby('fov'):
   W,H=int(dims.loc[f,'W']),int(dims.loc[f,'H']);im=Image.new('1',(W,H),0);draw=ImageDraw.Draw(im)
   xy=z[['x_local_px','y_local_px']].values
   for ix in z.groupby('cellID',sort=False).indices.values():
    if len(ix)>=3:draw.polygon(xy[ix].astype('f8').ravel().tolist(),fill=1)
   yield int(f),np.asarray(im),int(o.loc[f,'dx']),int(o.loc[f,'dy'])
def run(p):
 d=root/p
 if (d/'ready').exists():return
 label=pd.read_parquet(d/'labels.parquet');reg=[];total=np.zeros(len(genes(p)),int);ext=total.copy()
 assert set(genes(p)[ng[p]:])==set(probes[probes.unit==pkgunit[p]].target)
 for f,mask,dx,dy in masks(p):
  z=np.fromfile(d/f'{f}.bin',dtype=[('x','f4'),('y','f4'),('row','u4'),('g','u2'),('c','u2')]).view(np.recarray)
  z=z[z.g<len(total)];a=np.empty(len(z),dtype=dt).view(np.recarray)
  for col in ['row','g','c']:a[col]=z[col]
  a.fold=fold(p,z.row);h,w=mask.shape
  x=np.floor(z.x+dx).astype('i4');y=np.floor(z.y+dy).astype('i4')
  if p[0]=='C':y=4255-y
  a.x=x;a.y=y;valid=(x>=0)&(y>=0)&(x<w)&(y<h);a.e=2;a.e[valid]=~mask[y[valid],x[valid]]
  total+=np.bincount(a.g,minlength=len(total));ext+=np.bincount(a.g[a.e>0],minlength=len(total))
  gp=a.g==0
  reg.append(dict(pkg=p,fov=f,sample=group(p,f),dx=dx,dy=dy,width=w,height=h,y_flip=p[0]=='C',points=len(a),oob=int((~valid).sum()),GPX3_n=gp.sum(),GPX3_out=(gp&(a.e>0)).sum(),GPX3_oob=(gp&~valid).sum(),mask_area_px=mask.sum(),pixel_um=PX))
  q=label[label.fov==f];mx=max(int(a.c.max()),int(q.id.max()))
  counts(p,f,a,a.c,mx)
  np.save(d/f'{f}.npy',np.asarray(a))
  save(d/f'mask{f}.npz',mask=np.packbits(mask),shape=mask.shape)
 assert set(i['fov'] for i in reg)==set(fieldlist(p))
 pd.DataFrame(reg).to_csv('qc/'+p+'_registration.csv',index=False)
 u=units.loc[pkgunit[p]];k=u.multiplicity
 print(p,total[0],ext[0],total[1:ng[p]].sum(),ext[1:ng[p]].sum(),u.GPX3_out/k,flush=True)
 assert [total[0]*k,ext[0]*k,total[1:ng[p]].sum()*k,ext[1:ng[p]].sum()*k]==[u.GPX3_n,u.GPX3_out,u.other_n,u.other_out]
 (d/'ready').touch()
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 labels()
 with ProcessPoolExecutor(4) as ex:list(ex.map(run,sys.argv[1:] or pkgs[:9]))
