from pathlib import Path
import pandas as pd, numpy as np,zipfile
w=Path(__file__).resolve().parent

a=pd.read_csv(w/'withinD.csv.gz').merge(pd.read_csv(w/'subjects.csv'),on='FOV',validate='m:1')
pt=['LRP2','SLC5A2','SLC5A12']
b=a[a.gene.isin(pt)].drop_duplicates(['FOV','cell'])
print(len(b),b.nGP.sum(),b.FOV.nunique())
assert len(b)==7084 and b.nGP.sum()==55829
h=a.groupby(['sample','gene']).mean(numeric_only=True).reset_index()
s=h.groupby('gene').mean(numeric_only=True)
s['ncell']=a.groupby('gene').size()
s['npos']=a.groupby('gene').auPos.count()
s['npositive']=(h.au>.5).groupby(h.gene).sum()
print(s[['au','gp','ref','bluegp','blueref','auPos','gpPos','refPos','ncell','npos','npositive']].round(4).to_string())
assert (s.ncell==pd.read_csv(w/'InsideEdge_ByGene.csv').set_index('gene').cells).all()
v=h[h.gene.isin(pt)].groupby('sample').mean(numeric_only=True)
print(v.mean())
print((v.au>.5).sum(), (v.gp>v.ref).sum(),(v.auPos>.5).sum(),(v.gpPos>v.refPos).sum())
for col in [v.au,v.gp-v.ref,v.bluegp-v.blueref,v.auPos,v.gpPos-v.refPos]:
 print(np.percentile(col.values[np.random.default_rng(12).integers(0,17,size=(10000,17))].mean(1),[2.5,97.5]))
print(a.loc[a.gene.isin(pt)].dropna(subset=['auPos']).drop_duplicates(['FOV','cell']).shape)
a['overlap_pp']=50*(a.blueref-a.bluegp)
a['outside_pp']=100*(1-a.blueref)*(1-a.bluegp)*(a.auPos.fillna(.5)-.5)
a['excess_pp']=100*(a.au-.5)
assert np.max(abs(a.excess_pp-a.overlap_pp-a.outside_pp))<1e-8
g=a.groupby(['sample','gene']).mean(numeric_only=True).reset_index()
v=g[g.gene.isin(pt)].groupby('sample').mean(numeric_only=True)
print(v[['overlap_pp','outside_pp','excess_pp']].describe().round(4))
print('share',v.overlap_pp.mean()/v.excess_pp.mean())
bidx=np.random.default_rng(12).integers(0,17,size=(10000,17))
print(np.percentile(v.overlap_pp.values[bidx].mean(1)/v.excess_pp.values[bidx].mean(1),[2.5,97.5]))
print(g.groupby('gene')[['overlap_pp','outside_pp','excess_pp']].mean().round(3))
g.drop(columns='cell').to_csv(w/'ByDonorGene.csv',index=False)
v.drop(columns='cell').to_csv(w/'ByDonorPT.csv')

