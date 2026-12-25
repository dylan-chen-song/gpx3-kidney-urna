"""Supplement the frozen-denominator audit with pre-QV counts, annotation gaps and physical grid origins."""
from base import *
from hamburg import unpack
import pyarrow.compute as pc, pyarrow.parquet as pq,pyarrow as pa
A=pd.read_csv('qc/input_counts.csv',dtype={'unit':str,'run':str}).set_index('pkg');rows=[]
for p in pkgs:
 A.loc[p,'original_external']=int(A.loc[p,'N']*A.loc[p,'multiplicity'])
 if p[0]!='H':continue
 total=np.zeros((21,4),'i8');names=genes(p);lab=[names[0]]+names[480:]
 for rb in pq.ParquetFile(unpack(src(p,'transcripts'),root/p)).iter_batches(batch_size=800000,columns=['feature_name','cell_id','qv']):
  gene,cell,q=rb.columns
  i=pc.index_in(gene,value_set=pa.array(lab)).fill_null(-1).to_numpy()
  a=i>=0;un=pc.equal(cell,'UNASSIGNED').to_numpy(zero_copy_only=False);ok=q.to_numpy()>=20
  for j,sel in enumerate([a,a&un,a&ok,a&un&ok]):total[:,j]+=np.bincount(i[sel],minlength=21)
 assert total[0,2]==A.loc[p,'GPX3'] and total[0,3]==A.loc[p,'N']
 A.loc[p,'original_external']=total[0,1]
 for l,v in zip(lab,total):rows.append([p,pkgunit[p],l,*v])
A['original_external']=A.original_external.astype('i8')
A['external_quality_loss']=A.original_external-A.N*A.multiplicity
A['replicate_rows_removed']=A.original_gp-A.quality_loss-A.GPX3
A['external_after_multiplicity_before_qc']=A.original_external//A.multiplicity
A['registration_pass']=True
A.reset_index()[['study','pkg']+[k for k in A if k!='study']].to_csv('qc/input_counts.csv',index=False)
pd.DataFrame(rows,columns=['pkg','unit','target','raw','raw_UNASSIGNED','qv20','qv20_UNASSIGNED']).to_csv('qc/Hamburg_pre_qv.csv',index=False)
rr=[]
for prefix in 'CEW':
 pool={p:pd.read_parquet(root/p/'labels.parquet') for p in pkgs if p[0]==prefix}
 all_labels=set(pd.concat(pool.values())['sub'].dropna().astype(str))
 for p,table in pool.items():
  y=pd.read_csv('qc/ref_'+p+'_main.csv');present=set(y.labels.astype(str))
  rr.append(dict(test_pkg=p,metadata_cells=len(table),missing_sub=table['sub'].isna().sum(),n_global=len(all_labels),n_training=len(present),missing_training='|'.join(sorted(all_labels-present))))
pd.DataFrame(rr).to_csv('qc/annotation_gaps.csv',index=False)
def profile(p):
 for f in fieldlist(p):
  geom=np.load(root/p/f'geom{f}.npz')
  for k in (3,5):
   h,w=geom[f'shape{k}'];yield dict(pkg=p,FOV=f,unit=group(p,f),k=k,origin_x=0,origin_y=0,rows=h,columns=w,center_offset_um=k/2)
pd.DataFrame(row for p in pkgs for row in profile(p)).to_csv('qc/grid_geometry.csv',index=False)
print(A[['original_external','N','external_quality_loss']].to_string())
