from pathlib import Path
import os,numpy as np,pandas as pd
f=next((Path(os.environ['ROOT'])/'gpx3_spatial_data').glob('W*/*exprMat*'))
gen=Path('cache/W1/genes.txt').read_text().splitlines()
keep=[s for s in gen if not s.startswith(('Negative','SystemControl'))]
header=pd.read_csv(f,nrows=0).columns
print(len(keep),set(keep)-set(header),flush=True);assert set(keep)<=set(header)
data=pd.read_csv(f,usecols=['cell_ID','fov']+keep,dtype=np.int32)
data=data.loc[data.cell_ID>0]
res=[]
for k,d in data.groupby('fov'):
 a=np.fromfile('cache/W1/'+str(k)+'.tx','d,d,i,i')
 n=max(a['f2'].max(),d.cell_ID.max())+1
 tx=np.bincount(a['f2']*len(gen)+a['f3'],minlength=n*len(gen)).reshape(n,len(gen))[:,[gen.index(s) for s in keep]]
 assert (tx%2==0).all();tx//=2
 diff=tx[d.cell_ID]-d[keep].values
 res.append([k,len(d),d[keep].values.sum(),tx[d.cell_ID].sum(),np.count_nonzero(diff),np.abs(diff).sum(),tx.sum()-tx[d.cell_ID].sum()])
u=pd.DataFrame(res,columns='fov matrix_cells matrix_sum tx_matched_sum discrepancies abs_error tx_unlisted'.split())
print(u.sum());u.to_csv('W1_panel_QC.csv',index=False)
