from pathlib import Path
import numpy as np,pandas as pd,os
A=Path(os.getenv('ALLGENES','../../work/GPX3_allgenes_diffusion'))
p=pd.read_csv(A/'results/GPX3_by_unit.csv').query("branch=='legacy' and level=='sample_group'")
s=pd.read_csv('results/samples.csv').query("study=='Calgary'")
x=s.merge(p,left_on='sample',right_on='unit',validate='1:1',suffixes=('','_old'))
assert len(x)==17 and (x.g_n==x.total).all() and (x.g_O==x.O).all()
x['sample_gate_pp']=x.legacy_layer_pp*x.D/x.total
x[['sample','diagnosis','group','sample_gate_pp','excess_pp']].to_csv('results/Calgary_gate_audit.csv',index=False)
print(x.groupby('group')[['sample_gate_pp','excess_pp']].mean())
