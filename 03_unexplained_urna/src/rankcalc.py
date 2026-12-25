from fit import *
def vec(x):return np.asarray(x).ravel()
def divide(x,y):return np.divide(x,y,out=np.full(np.shape(x),np.nan,dtype=float),where=y>0)
def total(x):return vec(x.sum(axis=0))
def match(T,Y,O,U,NN,fold,main,cond=False,same=False):
 G=T.shape[1];A=Y if cond else T
 L=A.tocoo();b=L.row;g=L.col;cnt=L.data
 def pool(x):
  if not same:return vec(x.sum(axis=1))[b]
  ref=x@sp.csr_matrix((np.ones(G),(np.arange(G),fold)),shape=(G,K));return ref.toarray()[b,fold[g]]
 def take(x):return vec(x[b,g])
 den=pool(A)-cnt;ok=den>0;w=divide(cnt,den);w[~ok]=0
 def sumg(X):return np.bincount(g,weights=X,minlength=G)
 def stage(x):return sumg(take(x)*ok),sumg((pool(x)-take(x))*w)
 D=sumg(cnt*ok);n0=total(A);seen=sumg(ok)
 yo,ye=stage(Y);o,e=stage(O);u,eu=stage(U)
 mask=sp.csr_matrix((ok.astype('i4'),(g,b)),shape=(G,A.shape[0]))
 bg=np.zeros((G,NN[0].shape[1]),'i8')
 for k in range(K):
  z=fold==k;bg[z]=(mask[z]@NN[k]).toarray()
 B=np.quantile(bg,.99,axis=1);R=np.maximum(o-B,0);fit=main.fit_status.eq('tested').values;passed=main.p.values<.05
 # Score only detected, Rayleigh-rejected signal. Non-testable is a distinct status.
 gate=main.above_B.values;post=(o>B)&passed;keep=gate&passed
 raw_good=(main.total>main.B_total).values&passed
 def adjust(coef):return stage(O.multiply(coef).tocsr())
 pre_obs,pre_exp=adjust(gate);final_obs,final_exp=adjust(keep)
 lit_obs,lit_exp=adjust(raw_good);bh_obs,bh_exp=adjust(gate&(main.q_bh.values<.05))
 frac=main.R.values/np.maximum(main.O.values,1);rp,re=adjust(frac*passed)
 def pp(x,y):return 100*divide(x-y,D)
 assert np.max(np.abs(o*keep-final_obs))<1e-6
 ans=dict(D=D,total_base=n0,blocks=seen,coverage=divide(D,n0),Y_matched=yo,E0=ye,raw_pp=pp(yo,ye),O_matched=o,E1=e,other_pp=pp(o,e),U_matched=u,EU=eu,U_pp=pp(u,eu),B5=B,R5=R,
    one_before_pp=pp(R,e),one_after_pp=pp(R*passed,e),one_upper_pp=pp(R*(passed|~fit),e),
    gate_before_pp=pp(pre_obs,pre_exp),gate_after_pp=pp(final_obs,final_exp),gate_obs=final_obs,gate_exp=final_exp,
    legacy_layer_pp=pp(lit_obs,lit_exp),fdr_pp=pp(bh_obs,bh_exp),symmetric_pp=pp(rp,re),
    raw_OE=divide(yo,ye),gate_OE=divide(final_obs,final_exp),one_OE=divide(R*passed,e),R5_post=R*passed,
    R5_rate=divide(R*passed,D),matched_gate=post)
 if not cond and not same:ans['probe_match_counts']=[','.join(map(str,x)) for x in bg]
 return pd.DataFrame(ans)
def calculate(p,branch):
 d=P('intermediate')/p;sig='2.5' if branch=='grid25' else '2';mode='grid2' if branch=='grid2' else 'fold'
 dest=d/f'metrics_{branch}.parquet'
 if dest.exists():return
 L=len(genes(p));G=ng[p];M=L-G;fold=folds(p);names=genes(p)
 tbl=pd.read_parquet(d/'blocks.parquet');n=sp.load_npz(d/'n.npz');y=sp.load_npz(d/'y.npz');q=np.load(d/f'calls{sig}.npz')
 ext=np.load(d/'exterior.npz');g=ext['g'];b=ext['block'];bio=g<G;gt=g[bio];bt=b[bio];gn=g[~bio]-G;bn=b[~bio]
 state=q['grid2' if mode=='grid2' else 'bio'];neg=q['neg_grid2' if mode=='grid2' else 'neg']
 def matrix(blk,gi,sel,m):
  return sp.csr_matrix((np.ones(sel.sum(),'i4'),(blk[sel],gi[sel])),shape=(len(tbl),m))
 O=matrix(bt,gt,state==2,G);U=matrix(bt,gt,state==3,G)
 negmat=[matrix(bn,gn,neg[k]==2,M) for k in range(K)]
 fittab=pd.read_csv(d/f'fit{sig}.csv',dtype={'unit':str},float_precision='round_trip');data=[];checks=[]
 for u,ids in scopes(p):
  ii=np.flatnonzero(tbl.unit.isin(ids).values);T=n[ii,:G];Y=y[ii,:G];o=O[ii];uu=U[ii];nn=[x[ii] for x in negmat]
  a=fittab[(fittab.unit==u)&(fittab.model==mode)].reset_index(drop=True).copy()
  assert (a.gene.values==names[:G]).all() and np.array_equal(total(o),a.O.values) and np.array_equal(fold,a.fold.values)
  a['study']=units.loc[pkgunit[p],'study'];a['slide']=pkgunit[p];a['branch']=branch;a['level']='package' if u==pkgunit[p] else 'sample_group'
  a['total']=total(T);a['outside']=total(Y);a['U']=total(uu);a['C']=a.outside-a.U-a.O
  assert a.C.min()>=0
  phot=total(n[ii,G:]);a['B_total']=np.quantile(phot,.99);a['gate_historical']=phot.mean()+2*phot.std(ddof=int(p.startswith('H')))
  a['old_pass']=a.total>a.gate_historical
  for k in range(K):
   vals=total(nn[k]);thr=np.quantile(vals,.99)
   a.loc[fold==k,'B']=thr
   checks.extend(dict(pkg=p,unit=u,branch=branch,fold=k,probe=names[G+j],O=v,threshold=thr,total=phot[j]) for j,v in enumerate(vals))
  a['above_B']=a.O>a.B;a['R']=np.maximum(a.O-a.B,0);a['reject']=a.p<.05
  a['category']=np.select([~a.above_B,a.fit_status!='tested',~a.reject],['background','untested','compatible'],default='rejected')
  a['R_post']=a.R*a.reject;a['R_upper']=a.R*(a.reject|(a.fit_status!='tested'))
  for col in ['outside','C','O','U','R','R_post']:
   a[col+'_fraction']=divide(a[col].values,a.total.values)
  a['residual_by_outside']=divide(a.R.values,a.outside.values);a['post_by_outside']=divide(a.R_post.values,a.outside.values)
  z=match(T,Y,o,uu,nn,fold,a);cond=match(T,Y,o,uu,nn,fold,a,True)
  a=pd.concat([a,z,cond.add_prefix('cond_')],axis=1)
  if branch=='legacy':
   sf=match(T,Y,o,uu,nn,fold,a,False,True)
   for c in ['D','coverage','gate_after_pp','one_after_pp','raw_pp']:a['samefold_'+c]=sf[c]
  data.append(a)
 pd.DataFrame(checks).to_csv(d/f'probe_{branch}.csv',index=False)
 pd.concat(data,ignore_index=True).to_parquet(dest.with_suffix('.tmp'),index=False,compression='zstd');dest.with_suffix('.tmp').replace(dest)
 log(p,branch,'metrics')
if __name__=='__main__':
 import concurrent.futures as cf
 with cf.ProcessPoolExecutor(3) as pool:
  todo=[(p,t) for t in (sys.argv[1:] or ['legacy','grid25','grid2']) for p in pkgs];jobs=[]
  while todo:
   for p,t in todo.copy():
    s='2.5' if t=='grid25' else '2'
    if P(f'intermediate/{p}/fit{s}.csv').exists():
     jobs.append(pool.submit(calculate,p,t));todo.remove((p,t))
   for job in jobs:
    if job.done():job.result()
   if todo:time.sleep(2)
  for job in jobs:job.result()
