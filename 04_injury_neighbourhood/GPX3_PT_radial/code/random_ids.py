import pandas as pd,sys
from pathlib import Path
a=pd.concat([pd.read_csv(f) for f in Path(sys.argv[1]).glob('*centers.csv')])
u=a[a.rand.between(1,10000)].copy()
u['pkg']=u.cell.str.split('_').str[0].map({'Nephr':'E4','R1A':'E1','R2A':'E2','R3A':'E3'})
u['id']=u.cell.str.split('_').str[1].astype(int)
assert u.pkg.notna().all() and len(u)==10000
u.sort_values('rand')[['pkg','fov','id']].to_csv(Path(__file__).resolve().parents[1]/'inputs/edin_random10k.csv',index=False)
