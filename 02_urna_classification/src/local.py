from classify import *
import pyarrow.parquet as pq
R=P('results');long=R/'sparse';long.mkdir(exist_ok=True)
def blocks(p,u,fs,scale,full):
 G=ng[p];names=genes(p);M=len(names);tables=[];pieces=[];start=0
 for f in fs:
  a=get(p,f);x,y=grid(p,a,scale)
  sy=int(y.min());sx=int(x.min());nx=int(x.max())-sx+1
  key=(y-sy)*nx+x-sx
  allb=np.bincount(key);used=np.flatnonzero(allb);B=len(used)
  imap=np.empty(len(allb),'i4');imap[used]=np.arange(B);ib=imap[key]
  ext=a.e>0;t=a[ext];ie=ib[ext];h=np.load(root/p/f'hold{f}.npz')
  assert np.array_equal(h['row'],t.row);state=h['state']
  gp=a.g==0;other=(a.g<G)&(~gp);X=t.g==0;Y=(t.g>0)&(t.g<G)
  cnt=lambda x:np.bincount(x,minlength=B).astype('i4')
  frame=dict(FOV=np.full(B,f,'i4'),bx=(used%nx+sx).astype('i4'),by=(used//nx+sy).astype('i4'),n=cnt(ib[gp]),m=cnt(ib[other]),y=cnt(ie[X]),z=cnt(ie[Y]),u=cnt(ie[X&(state[:,0]==3)]),v=cnt(ie[Y&(state[:,0]==3)]))
  for j in range(4 if scale==64 and not full else 1):
   O=state[:,j]==2;frame['o'+str(j)]=cnt(ie[X&O]);frame['p'+str(j)]=cnt(ie[Y&O])
   sel=O&~X
   pieces.append((j,ie[sel]+start,t.g[sel]))
  if full:
   # Sparse physical block x gene ledger. Block index follows the unit-local row order.
   nbg=B*M
   assert nbg<2**31
   ids=ib*M+a.g;ext_id=ids[ext];freq=np.bincount(ids,minlength=nbg)
   ij=np.flatnonzero(freq);tot=freq[ij].astype('i4');del freq
   def by(q):return np.bincount(q,minlength=nbg)[ij].astype('i4')
   outside=by(ext_id);o=by(ext_id[state[:,0]==2]);un=by(ext_id[state[:,0]==3]);c=outside-o-un;assert c.min()>=0
   assert tot.sum()==len(a) and outside.sum()==len(t)
   tbl=pa.table(dict(block=(ij//M+start).astype('i4'),gene=(ij%M).astype('i2'),total=tot,outside=outside,C=c,O=o,U=un))
   if not start:writer=pq.ParquetWriter(long/(u+'.parquet'),tbl.schema,compression='zstd')
   writer.write_table(tbl);del ids,ext_id,ij,tot,outside,o,un,c,tbl
  tables.append(pd.DataFrame(frame));start+=B
 if full:writer.close()
 df=pd.concat(tables,ignore_index=True);df['block']=np.arange(start,dtype='i4')
 for k,v in meta(p,u).items():df[k]=v
 if full:
  df.rename(columns={'o0':'o','p0':'p'}).to_parquet(root/p/(u+'_blocks.parquet'),compression='zstd',index=False)
 trans={}
 for j in set(t[0] for t in pieces):
  i=np.concatenate([v[1] for v in pieces if v[0]==j]);g=np.concatenate([v[2] for v in pieces if v[0]==j])
  assert np.array_equal(np.bincount(i[g<G],minlength=len(df)),df['p'+str(j)])
  trans[j]=(i,g)
 return df,trans
def summarize(p,u,scale,df,t,j,cond,remove=False):
 G=ng[p];M=len(genes(p))
 n,m,y,z,o,other,un,v=[df[k].to_numpy(dtype='i8') for k in ['n','m','y','z','o'+str(j),'p'+str(j),'u','v']]
 if cond:n,m=y.copy(),z.copy()
 original=n.sum()
 if remove:n=n-un;m=m-v;y=y-un;z=z-v;un=np.zeros_like(un);v=un
 ok=(n>0)&(m>0);w=np.zeros_like(n,dtype=float);w[ok]=n[ok]/m[ok];D=n[ok].sum()
 assert D>0
 Y=y[ok].sum();E0=w@z;O=o[ok].sum();E1=w@other;U=un[ok].sum();EU=w@v
 i,g=t;gene=np.bincount(g[ok[i]],minlength=M);weighted=np.bincount(g,weights=w[i],minlength=M)
 Z=gene[1:G];probes=gene[G:];ex=weighted[1:G]
 assert Z.sum()==other[ok].sum() and abs(ex.sum()-E1)<1e-6
 one=dict(**meta(p,u),denominator='outside' if cond else 'all',scale=scale,setting=['grid_Q10','tx_Q10','grid_Q5','grid_Q20'][j] if not remove else 'exclude_U',original=original,total=n.sum(),D=D,coverage=D/n.sum(),original_coverage=D/original,blocks=ok.sum(),Y=Y,E0=E0,O5=O,E1=E1,U=U,EU=EU,reference_n=m[ok].sum(),reference_out=z[ok].sum(),reference_O=other[ok].sum(),reference_U=v[ok].sum(),reference_U_pct=100*v[ok].sum()/m[ok].sum(),probe_counts=json.dumps(dict(zip(genes(p)[G:],map(int,probes))),separators=(',',':')))
 def rate(k,a,b):
  one[k+'_obs_pct']=100*a/D;one[k+'_exp_pct']=100*b/D;one[k+'_OE']=a/b if b>0 else np.nan;one['delta'+k]=100*(a-b)/D
 rate('0',Y,E0);rate('1',O,E1);rate('U',U,EU);rate('C',Y-O-U,E0-E1-EU)
 assert abs(one['delta0']-one['delta1']-one['deltaU']-one['deltaC'])<1e-8
 for method,B in [('p99',np.quantile(probes,cfg['p_background'])),('mean',probes.mean()),('max',probes.max())]:
  R5=max(O-B,0);a=np.maximum(Z-B,0)/np.maximum(1,Z);E2=a@ex
  assert 0<=E2<=E1+1e-6
  suffix='' if method=='p99' else '_'+method
  for k,val in [('B5',B),('R5',R5),('E2',E2),('depleted',np.sum((Z>0)&(Z<=B))),('deducted_fraction',1-E2/E1 if E1>0 else np.nan)]:one[k+suffix]=val
  rate('2_one'+suffix,R5,E1);rate('2_sym'+suffix,R5,E2)
  assert one['delta2_one'+suffix]<=one['delta2_sym'+suffix]+1e-7
 one['one_minus_raw']=one['delta2_one']-one['delta0'];one['sym_minus_raw']=one['delta2_sym']-one['delta0'];one['one_minus_O']=one['delta2_one']-one['delta1'];one['sym_minus_O']=one['delta2_sym']-one['delta1']
 return one
def compute_pkg(p,task):
 data=[];main=task=='primary'
 for unit in groups(p):
  fs=[f for f in fieldlist(p) if group(p,f)==unit]
  for scale in (cfg['local_scale_um'][:1] if main else cfg['local_scale_um']):
   df,trans=blocks(p,unit,fs,scale,main)
   for cond in (False,True):
    for j,t in trans.items():
     data.append(summarize(p,unit,scale,df,t,j,cond))
     if not main and scale==64 and j==0:data.append(summarize(p,unit,scale,df,t,j,cond,True))
  log(task,p,unit)
 pd.DataFrame(data).to_csv(root/p/(task+'_local.csv'),index=False)
if __name__=='__main__':
 task=sys.argv[1];main=task=='primary'
 for p in pkgs:
  while not (root/p/'R5_missing.csv').exists():time.sleep(2)
  if not (root/p/(task+'_local.csv')).exists():compute_pkg(p,task)
 df=pd.concat([pd.read_csv(root/p/(task+'_local.csv'),dtype={'unit':str,'slide':str}) for p in pkgs])
 df.to_csv(R/('R5_by_unit.csv' if main else 'R5_sensitivity.csv'),index=False)
 if main:
  df[df.denominator=='outside'].to_csv(R/'local_holdout.csv',index=False)
  pd.concat([pd.read_parquet(root/p/(u+'_blocks.parquet')) for p in pkgs for u in groups(p)]).to_parquet(R/'R5_blocks.parquet',compression='zstd',index=False)
  pd.DataFrame([dict(pkg=p,gene=i,name=g,kind='negative' if i>=ng[p] else 'GPX3' if i==0 else 'reference') for p in pkgs for i,g in enumerate(genes(p))]).to_csv(R/'gene_key.csv',index=False)
  print(df.groupby(['denominator','study'])[['coverage','delta0','delta1','deltaU','delta2_one','delta2_sym']].mean().to_string())
