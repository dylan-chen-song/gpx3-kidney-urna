import pandas as pd,numpy as np
c=pd.read_csv('fov_level_crosswalk.csv')
c['s']=c.slide.str[0].astype(int);c['f']=c.fov
x=pd.concat([pd.read_csv(f'result{i}.csv')for i in range(1,5)])
df=x.merge(c[['s','f','sample']],on=['s','f'],validate='m:1')
assert len(x)==len(df)
print(len(df),df['sample'].nunique())
names='GPX3 LRP2 SLC5A2 SLC5A12 SPP1 S100A6 PIEZO2 CD24 MTRNR2L1 IL11 MIF NEAT1 HSPB1 VTN'.split()
df['gene']=df.g.map(dict(enumerate(names)))
sub=df[df.pt>=2].copy()
a=sub[sub.g<=3]
r=a.drop_duplicates(['s','f','cell'])
assert len(r)==7084 and r.n.sum()==55829
cols=['au','gp','ref','area','gd','rd']
res=sub.groupby(['sample','gene'])[cols].mean()
res.to_csv('ByPatientGene.csv')
p=res.loc[res.index.get_level_values('gene').isin(names[1:4])].groupby(level=0).mean()
p.to_csv('ByPatientPT.csv')
q=res.groupby(level=1).mean()
q['patients_positive']=(res.au>.5).groupby(level=1).sum()
q['patients']=res.groupby(level=1).size()
q['cells']=sub.groupby('gene').size()
q.to_csv('ByGene.csv')
print(q,p.mean())
print('unique',r.groupby('sample')[['gp','gd','area']].mean().mean())
assert len(p)==17 and (p.au>.5).all() and abs(p.au.mean()-.66)<.0001
assert (a.gp.between(0,1)).all() and (a.au.between(0,1)).all()

