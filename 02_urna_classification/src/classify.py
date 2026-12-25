from maps import *
from collections import defaultdict
def meta(p,u):
 v=pkgunit[p];r=units.loc[v]
 return dict(study=r.study,unit=u,pkg=p,slide=v,run=r.run,donor=u if p[0]=='C' else '')
def evaluate(p,fs,k,bw,mode,fold=-1,cuts=(.4,),qq=(10,),weights=('grid',),ext=None):
 # Collect calibration data first, no target/control contributions to calibration.
 vals=defaultdict(list);chunks=[];stats=[]
 for f in fs:
  m=np.load(root/p/f'geom{f}.npz');h,w=m[f'shape{k}'];inside=np.unpackbits(m[f'grid{k}'],count=int(h*w)).astype(bool)
  S,flag,cnt=unpacked(mpath(p,f,k,bw,fold,mode),int(h*w))
  for cut in cuts:
   good=(flag==0) if cut==.4 else ((flag==0)|(flag==4))
   if 'grid' in weights:vals[(cut,'grid')].append(S[inside&good])
   if 'tx' in weights:
    z=good&(cnt>0);vals[(cut,'tx')].append(np.repeat(S[z],cnt[z].astype(np.intp)))
   stats.append((cut,good.sum(),len(flag),np.sum((flag==1)|((flag==4)&(cut==.4))),np.sum(flag==2),np.sum(flag==5)))
  # Buffer the held-out scores. Classification takes place only after calibration.
  if ext is None:
   a=get(p,f);ix=np.flatnonzero((a.e>0)&((a.g==0)|(a.g>=ng[p])));a=a[ix]
  else:
   t=ext[f];ix=np.flatnonzero(t.fold==fold);a=t[ix]
  x,y=grid(p,a,k);b=y*w+x;b[a.e==2]=-1;bad=b<0
  ff=flag[b].copy();ff[bad]=6;s=S[b].copy();s[bad]=np.nan
  chunks.append((f,ix,b,s,ff,a))
 thresholds={};rows=[]
 for (cut,weight),arr in vals.items():
  values=np.concatenate(arr)
  assert len(values) and np.isfinite(values).all()
  ss=np.array([r[1:] for r in stats if r[0]==cut]).sum(0)
  for q,T in zip(qq,np.quantile(values,np.array(qq)/100,method='linear')):
   thresholds[cut,weight,q]=T
   rows.append(dict(k=k,sigma=bw,cut=cut,weight=weight,q=q,T=T,n_calibration=len(values),tie_rate=(values==float(T)).mean() if np.float32(T)==T else 0,pass_rate=(values.astype('f8')>T).mean(),fold=fold,reference=mode,valid_grid=ss[0],total_grid=ss[1],low_grid=ss[2],zero_grid=ss[3],outside_support=ss[4],excluded_fraction=1-ss[0]/ss[1]))
 return thresholds,rows,chunks,vals
def label(S,flag,cut,T):
 good=(flag==0)|((flag==4)&(cut==.2))
 return np.where(good, np.where(S.astype('f8')>T,1,2),3).astype('u1')
def reasons(flag):
 return np.array(['','low','zero_vector','invalid_score','low','outside_support','out_of_bounds'])[flag]
def divide(x,y):
 return (x/y if y else np.inf if x else np.nan)
def main_group(p,u,task):
 fs=[f for f in fieldlist(p) if group(p,f)==u];G=ng[p];names=genes(p);M=len(names);base=meta(p,u)
 total=sum(np.bincount(get(p,f).g,minlength=M) for f in fs);assert (total[G:]>0).all()
 rows=[];thresholds=[];ctrls=[];reasons_out=[];points=[]
 modes=[(3,2.5,'main')] if task=='primary' else [(3,2.5,'main'),(3,2,'main'),(5,2.5,'main'),(5,2,'main'),(3,2,'legacy' if p[0]!='H' else 'main')]
 for i,(k,bw,mode) in enumerate(modes):
  legacy=i==4
  cuts=(.4,) if task=='primary' or legacy else (.4,.2)
  qq=(round(100*primary['quantile']),) if task=='primary' or legacy else tuple(dict.fromkeys([round(100*primary['quantile'])]+[round(100*q) for q in sens['quantile']]))
  weights=('tx',) if legacy else ('grid','tx') if task!='primary' and k==3 else ('grid',)
  ts,cal,chunks,vals=evaluate(p,fs,k,bw,mode,cuts=cuts,qq=qq,weights=weights)
  thresholds.extend([{**base,**v,'legacy':legacy} for v in cal])
  A=np.concatenate([a[-1] for a in chunks]).view(np.recarray);S=np.concatenate([a[3] for a in chunks]);flag=np.concatenate([a[4] for a in chunks])
  gp=A.g==0
  if i==0:
   original=label(S,flag,.4,ts[.4,'grid',10])[gp]
   if task=='primary':
    fovs=np.concatenate([np.full(len(a[-1]),a[0],'i4') for a in chunks])[gp]
    T=ts[.4,'grid',10];x,y=xy(p,A[gp])
    df=pd.DataFrame(dict(**base,FOV=fovs,source_row=A.row[gp],x=x,y=y,coord_unit='um',coordinate_frame='slide' if p[0]=='H' else 'FOV registered',original='UNASSIGNED' if p[0]=='H' else 'mask_out',grid_id=np.concatenate([a[2] for a in chunks])[gp],S=np.where(original==3,np.nan,S[gp]),T=T,state=np.array(['','C','O','U'])[original],U_reason=reasons(flag[gp]),fold=A.fold[gp]))
    df['point_id']=p+':'+df.source_row.astype(str);df['S_minus_T']=df.S.astype('f8')-T;points.append(df)
    for typ,v in [('inside',np.concatenate(vals[.4,'grid'])),('GPX3',S[gp&(flag==0)])]:
     pd.DataFrame(dict(unit=u,distribution=typ,quantile=np.linspace(0,1,501),score=np.quantile(v,np.linspace(0,1,501)),T=T)).to_csv(root/p/(u+'_'+typ+'_cdf.csv'),index=False)
  for (cut,wt,q),T in ts.items():
   if wt=='tx' and (cut!=.4 or q!=10):continue
   key='legacy_tx' if legacy else f'g{k}_s{bw:g}_b{cut:g}_{wt}_Q{q}'
   common=dict(**base,config=key,k=k,sigma=bw,cut=cut,weight=wt,q=q,T=T)
   cl=label(S,flag,cut,T)
   a=np.bincount(A.g.astype(int)*4+cl,minlength=4*M).reshape(M,4);assert a.sum()==len(A)
   C,O,U=a[0,1:];N=int(C+O+U);assert N==gp.sum() and N>0
   for j in range(G,M):
    ctrls.append(dict(**common,probe=names[j],total=total[j],outside=a[j].sum(),C=a[j,1],O=a[j,2],U=a[j,3],missing=False,multiplicity=units.loc[pkgunit[p],'multiplicity'],quality='QV>=20' if p[0]=='H' else 'native'))
   B=np.quantile(a[G:,2],cfg['p_background']);mx=a[G:,2].max();bg=min(B,O);R=max(O-B,0.);Btot=np.quantile(total[G:],cfg['p_background'])
   assert abs(C+bg+R+U-N)<1e-7
   lc=cl[gp];pair=(original!=3)&(lc!=3);old=(original==2)&pair;new=(lc==2)&pair
   ratio=divide(int(O),B);lg=np.log(ratio) if ratio>0 else (-np.inf if ratio==0 else np.nan)
   rows.append(dict(**common,N=N,C=C,O=O,U=U,p_C=C/N,p_O=O/N,p_U=U/N,evaluable=(C+O)/N,C_valid=divide(C,C+O),O_upper=(O+U)/N,B=B,B_max=mx,O_over_B=ratio,ln_ratio=lg,comparison='>' if O>B else '<' if O<B else '=',M_bg=bg,R=R,p_bg=bg/N,p_R=R/N,p_Rmax=max(O-mx,0.)/N,M_bg_over_O=divide(bg,O),R_over_O=divide(R,O),GPX3_total=total[0],B_total=Btot,legacy_total_count_diagnostic=divide(total[0],Btot),common_valid=pair.sum(),C_to_O=((original==1)&new).sum(),O_to_C=(old&(lc==1)).sum(),Jaccard=divide((old&new).sum(),(old|new).sum())))
   for typ,mask in [('GPX3',gp),('probe',~gp)]:
    reasons_out.append(dict(**common,kind=typ,**{r:np.sum(mask&(cl==3)&np.isin(flag,codes)) for r,codes in [('low',[1,4]),('zero_vector',[2]),('invalid_score',[3]),('outside_support',[5]),('out_of_bounds',[6]),('registration_failed',[]),('no_reference',[])]}))
  del vals,chunks
 return rows,thresholds,ctrls,reasons_out,points
def run(p,task):
 z=[main_group(p,u,task) for u in groups(p)]
 d=root/p
 for i,k in enumerate(['summary','thresholds','probes','missing','gp']):
  v=sum([t[i] for t in z],[])
  if i==4:
   if v:pd.concat(v).to_parquet(d/'gp.parquet',index=False)
  else:pd.DataFrame(v).to_csv(d/f'{task}_{k}.csv',index=False)
 log(p,task,'done')
def collect(task):
 for nm,dest in [('summary','results/R4_by_unit' if task=='primary' else 'results/sensitivity'),('probes','results/control_by_probe' if task=='primary' else 'results/control_sensitivity'),('thresholds','qc/thresholds' if task=='primary' else 'qc/threshold_sensitivity'),('missing','qc/unscorable' if task=='primary' else 'qc/unscorable_sensitivity')]:
  x=pd.concat([pd.read_csv(root/p/f'{task}_{nm}.csv',dtype={'unit':str,'slide':str}) for p in pkgs])
  x.to_csv(dest+'.csv',index=False)
  if nm=='summary':
   if task=='primary':
    x.loc[:,:'O_upper'].to_csv('results/R3_by_unit.csv',index=False)
    print(x.groupby('study')[['N','p_C','p_O','p_U','p_bg','p_R','p_Rmax']].mean())
   else:x[(x.sigma==2)&(x.k==3)&(x.q==10)&(x.cut==.4)|((x.sigma==2.5)&(x.k==3)&(x.q==10)&(x.cut==.4))].to_csv('results/legacy_comparison.csv',index=False)
 if task=='primary':
  z=pd.concat([pd.read_parquet(root/p/'gp.parquet') for p in pkgs]);assert z.point_id.is_unique and len(z)==pd.read_csv('qc/input_counts.csv').N.sum()
  z.to_parquet('results/GPX3_points.parquet',index=False,compression='zstd')
  pd.concat([pd.read_csv(f,dtype={'unit':str}) for f in sorted(root.glob('*/*_cdf.csv'))]).to_csv('figures/Fig3_ecdf.csv',index=False)
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 task=sys.argv[1]
 with ProcessPoolExecutor(2) as ex:list(ex.map(run,pkgs,[task]*len(pkgs)))
 collect(task)
