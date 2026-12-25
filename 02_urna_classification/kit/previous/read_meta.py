from prepare import *
v=pd.read_csv(raw/'GSE325587_processed_metadata.csv.gz',usecols=['cell_ID','cell_types_full','fovAnnotation'])
v[['pkg','fov','id']]=v.cell_ID.str.split('_',expand=True).iloc[:,1:];v['pkg']='C'+v.pkg;v[['fov','id']]=v[['fov','id']].astype(int)
v=v.merge(pd.read_csv('ref/C_labels.csv.gz'),how='left',on=['pkg','fov','id'],validate='1:1')
assert v.vendor.notna().all() and (v.cell_types_full.str.contains('proximal tubule',case=False)==v.vendor).all()
v.to_csv('vpt.csv.gz',index=False)
