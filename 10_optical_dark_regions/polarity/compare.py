exec(open("supplement.py").read().split("ag=pd.read_csv")[0])
x=pd.read_csv('anchors.csv.gz').query('not prior and g>=0 and a').copy()
x['unit']=x.anchor*32+np.floor(x.ro);x['pos']=(x.co>0).astype(float)
a=x[x.g==gp][['cid','unit','pos']]
b=x[x.g!=gp];f=['cid','unit'];bg=b.groupby(f).agg(background=('pos','mean'),points=('pos','size')).reset_index()
data=[];dd=[]
for group in ['PT','ten','DAPI3']:
 gr=groups[group]
 for variant in (['PT','noLRP2','LRP2'] if group=='PT' else [group]):
  codes=[G.index(u) for u in (gr if variant==group else (gr[1:] if variant=='noLRP2' else gr[:1]))]
  t=b[b.g.isin(codes)]
  e=t.groupby(f).agg(pool=('pos','mean')).reset_index()
  r=a.merge(e,on=f).merge(bg[bg.points>=3],on=f)
  z=convert(r.groupby('cid').agg(n=('pos','size'),focal=('pos','mean'),pool=('pool','mean'),other=('background','mean')).reset_index())
  g=z.groupby('donor');y=g[['focal','pool','other']].mean();y['n']=g.n.sum();y['regions']=g.size()
  y['pass20']=(y.n>=20)&(y.regions>=3);y['group']=variant;dd.append(y.reset_index())
  for ok in [0,1]:
   v=y[y.pass20] if ok else y
   for c in ['pool','other']:
    diff=100*(v.focal-v[c]);lo,hi=np.percentile(rng.choice(diff.values,(10000,len(v))).mean(1),[2.5,97.5]) if len(v)>=4 else (np.nan,np.nan)
    data.append([variant,ok,c,len(v),v.n.sum(),v.regions.sum(),v.focal.mean(),v[c].mean(),diff.mean(),lo,hi,(diff>0).sum()])
p=pd.DataFrame(data,columns='group support against donors n regions focal ref diff lo hi pos'.split())
p.to_csv('same_points.csv',index=False);pd.concat(dd).to_csv('same_points_donors.csv',index=False);print(p.round(3).to_string(index=False))
