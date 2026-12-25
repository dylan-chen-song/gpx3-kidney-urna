from train import *
def classify(p,sigma):
 d=P('intermediate')/p;dest=d/f'calls{sigma}.npz'
 if dest.exists():return
 ext=np.load(d/'exterior.npz');g=ext['g'];r=ext['row'];G=ng[p];L=len(genes(p));bi=g<G;fold=folds(p)
 look=np.full(int(r.max())+1,-1,'i4');look[r]=np.arange(len(r),dtype='i4')
 assert np.array_equal(look[r],np.arange(len(r)))
 negpos=np.full(len(r),-1,'i4');negpos[~bi]=np.arange((~bi).sum());codes=np.zeros((len(r),2),'u1');neg=np.zeros((K+1,(~bi).sum(),2),'u1')
 old=np.zeros((len(r),2),'u1')
 for k in range(-1,K):
  q=np.load(d/f'scores_{sigma}_{k}.npz');i=look[q['row']];v=q['state']
  assert (i>=0).all() and np.array_equal(g[i],q['g']) and len(i)==np.unique(i).size
  ii=i[bi[i]];ok=bi[i]
  neg[k,negpos[i[~ok]]]=v[~ok]
  if k==-1:
   assert (g[ii]==0).all();old[ii]=v[ok]
  else:
   assert (fold[g[ii]]==k).all() and not codes[ii].any()
   codes[ii]=v[ok]
 assert np.all(neg>0) and np.all(codes[bi]>0) and np.all(old[g==0]>0)
 tab=pd.read_parquet(d/'blocks.parquet');z=tab.unit.values[ext['block'][g==0]];k=0 if sigma=='2' else 1
 src=pd.read_csv('inputs/legacy_comparison.csv',dtype={'unit':str})
 ctrl=pd.read_csv(root.parent/'results'/('control_sensitivity.csv' if k==0 else 'control_by_probe.csv'),dtype={'unit':str})
 rows=[];conf='legacy_tx' if k==0 else 'g3_s2.5_b0.4_grid_Q10'
 for u in groups(p):
  one=src[(src.unit==u)&(src.config==conf)].iloc[0]
  y=old[g==0,k][z==u];cc=np.bincount(y,minlength=4)[1:];assert np.array_equal(cc,one[['C','O','U']].values)
  jj=tab.unit.values[ext['block'][~bi]]==u
  cnt=np.bincount(g[~bi][jj&(neg[-1,:,k]==2)]-G,minlength=L-G)
  assert np.array_equal(cnt,ctrl[(ctrl.unit==u)&(ctrl.config==conf)].set_index('probe').loc[genes(p)[G:],'O'].values)
  rows.append(dict(pkg=p,unit=u,config=conf,C=cc[0],O=cc[1],U=cc[2],neg_count=len(cnt),confirmed=True))
 pd.DataFrame(rows).to_csv(d/f'validation{sigma}.csv',index=False)
 save(dest,bio=codes[bi,k],neg=neg[:,:,k],gp_single=old[g==0,k],grid2=codes[bi,1] if k==0 else [],neg_grid2=neg[:,:,1] if k==0 else [])
 log(p,sigma,'classified')
if __name__=='__main__':
 for sig in sys.argv[1:] or ['2','2.5']:
  todo=pkgs.copy()
  while todo:
   for p in todo.copy():
    d=P('intermediate')/p
    if (d/'exterior.npz').is_file() and (d/f'scores_{sig}_9.npz').is_file():
     classify(p,sig);todo.remove(p)
   if todo:time.sleep(2)
