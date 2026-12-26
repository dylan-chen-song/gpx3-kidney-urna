from pathlib import Path
import os,sys,gzip,ctypes as ct,shutil
import numpy as np,pandas as pd,pyarrow.parquet as pq
base=Path(os.getenv('ROOT','..'))
d=Path('decomp');d.mkdir(exist_ok=True)
labels=pd.read_csv('ref/feature_filter_membership_ddof0.csv',dtype={'slide':str})
labels=labels[labels.feature_type=='Gene Expression']
h=pd.Index(sorted(labels.name.unique()))
c=pd.Index(Path('ref/calgary.txt').read_text().splitlines())
common=h.intersection(c);assert len(common)==246
marks=['LRP2','SLC5A2','SLC5A12']
assert set(marks+['GPX3'])<=set(common)
def masks(genes):
 return 4*genes.isin(common).astype('i')+(genes=='GPX3')+sum((8<<i)*(genes==m) for i,m in enumerate(marks))
lib=ct.CDLL('./libcompare.so')
lib.compare.argtypes=[ct.c_int]*3+[ct.c_void_p]*8;lib.compare.restype=None
def conditional_null(o,g,on,gn,wx):
 # Null: relabel within each cell x compartment. Ties contribute one half.
 cross=(o+g)*(on+gn)
 p=np.divide(wx,cross,out=np.zeros_like(wx),where=cross>0)
 total=(g+gn)*(o+on)
 diff=np.divide(g*on-gn*o,total,out=np.zeros_like(wx),where=total>0)
 return .5+diff*(p-.5)
def compute(name,isC,polys,batches,genes):
 key,idx=pd.factorize(polys[0])
 assert np.all(key[1:]>=key[:-1]) and key.min()==0
 starts=np.r_[0,np.cumsum(np.bincount(key))].astype('i')
 X,Y=[np.ascontiguousarray(z,dtype='d') for z in polys[1:]]
 cell=pd.Index(idx)
 codes=masks(genes)
 parts=[];nGP=0;ctn=np.zeros(len(genes))
 for cid,x,y,gn,nuc in batches:
  j=genes.get_indexer(gn)
  i=cell.get_indexer(cid)
  if not isC:assert not ((i<0)&(j>=0)).any()
  b=(i>=0)&(j>=0)
  ctn+=np.bincount(j[b],minlength=len(genes))
  assert np.isin(nuc[b],[0,1]).all()
  parts.append((i[b].astype('i'),x[b],y[b],(codes[j[b]]+2*nuc[b]).astype('i')))
 if not isC:
  z=labels[labels.slide==name].set_index('name').loc[genes]
  assert np.array_equal(ctn,(z.qv20_total_n-z.qv20_outside_n).to_numpy())
 ids,x,y,fl=[np.concatenate(k).astype(typ,copy=False) for k,typ in zip(zip(*parts),'iddi')]
 del parts
 assert ids.max()<len(cell) and ids.min()>=0
 result=np.zeros((len(cell),2,2,9))
 args=[starts,X,Y,ids,x,y,fl,result]
 assert all(a.flags.c_contiguous for a in args)
 lib.compare(len(cell),len(ids),int(isC),*(a.ctypes.data for a in args))
 res=[]
 for panel in range(2):
  for strict in range(2):
   m,o,g,on,gn,wa,wc,wn,wx=result[:,panel,strict,:].T
   allpairs=(o+on)*(g+gn);nn=o*g;nu=on*gn
   assert (wa<=allpairs).all() and (wc<=nn).all() and (wn<=nu).all()
   expected=conditional_null(o,g,on,gn,wx)
   for k in [0,1,2]:
    keep=(m>=k)&(nn>0)
    assert keep.sum()>0
    vals=dict(platform='Calgary' if isC else 'Hamburg',unit=name,panel=['all','shared246'][panel],strict=strict,scope=k,cells=int(keep.sum()),gp_nonN=int(g[keep].sum()),all_win=(wa[keep]/allpairs[keep]).sum(),nonN_win=(wc[keep]/nn[keep]).sum())
    for term,den,num in [('nuclear',nu,wn),('allEligible',allpairs,wa)]:
     b=(m>=k)&(den>0)
     vals[term+'_cells']=b.sum()
     vals[term+'_win']=(num[b]/den[b]).sum()
    vals["allEligible_exp"]=expected[(m>=k)&(allpairs>0)].sum()
    vals["paired_exp"]=expected[keep].sum()
    res.append(vals)
 res=pd.DataFrame(res)
 if not isC:
  sp=pd.read_csv('localization/'+name+'_sp.csv')
  for k in range(3):
   a=res.query("panel=='all' and strict==0 and scope==@k").iloc[0]
   z=sp.query("mode==0 and scope==@k and metric=='Peripheral' and gene=='GPX3'").iloc[0]
   assert a.allEligible_cells==z.cells,(a,z)
 res.to_csv(d/(name+'.csv'),index=False)
 print(name,'ok',flush=True)
def unpack(path):
 dest=d/path.stem
 with gzip.open(path,'rb') as fin,dest.open('wb') as fout:shutil.copyfileobj(fin,fout,4*1024**2)
 return dest
def xen(s):
 p=unpack(next(Path('raw').glob('*_'+s+'_cell_boundaries.parquet.gz')))
 t=pq.read_table(p,columns=['cell_id','vertex_x','vertex_y']).to_pandas();p.unlink()
 p=unpack(next(Path('raw').glob('*_'+s+'_transcripts.parquet.gz')))
 def batches():
  for z in pq.ParquetFile(p).iter_batches(700000,columns=['cell_id','x_location','y_location','feature_name','overlaps_nucleus','qv']):
   a=z.to_pandas()
   v=(a.qv>=20)&(a.cell_id!='UNASSIGNED')
   yield tuple(a[q].to_numpy()[v] for q in a.columns[:5])
 compute(s,False,[t[q].to_numpy() for q in t],batches(),h);p.unlink()
def cal(s):
 root=base/'gpx3_spatial_data'/'Calgary_GSE325587'
 f=next(root.glob('*Slide'+s[1]+'A_tx_file.csv.gz'))
 t=pd.read_csv(next(root.glob('*Slide'+s[1]+'A-polygons.csv.gz')),usecols=['fov','cellID','x_local_px','y_local_px'])
 def batches():
  for a in pd.read_csv(f,usecols=['fov','cell_ID','x_local_px','y_local_px','target','CellComp'],chunksize=600000,dtype={'CellComp':'category','target':'category'}):
   a=a[a.cell_ID>0]
   assert a.CellComp.isin(['Nuclear','Cytoplasm','Membrane']).all()
   yield (a.fov*100000+a.cell_ID).to_numpy(),a.x_local_px.to_numpy(),a.y_local_px.to_numpy(),a.target.to_numpy(),(a.CellComp=='Nuclear').to_numpy()
 compute(s,True,[(t.fov*100000+t.cellID).to_numpy(),t.x_local_px.to_numpy(),t.y_local_px.to_numpy()],batches(),c)
if __name__=='__main__':
 for s in ['C1','C2','C3','C4']+sorted(labels.slide.unique()):
  if (d/(s+'.csv')).exists():continue
  if s[0]=='C':cal(s)
  elif Path('localization/'+s+'.done').exists():xen(s)
