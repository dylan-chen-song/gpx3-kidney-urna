from train import *
import glob
def gather(label):
 home=P('replicate') if label=='repeat' else P('.')
 def read(f):return pd.read_csv(f,dtype={'unit':str,'slide':str},float_precision='round_trip')
 m=home/'intermediate';v=home/'qc'
 for s,k in [('threshold_*','thresholds'),('probe_*','background'),('validation*','single_gene_recovery')]:
  d=pd.concat([read(f) for f in sorted(m.glob('*/'+s+'.csv'))],ignore_index=True)
  d.to_csv(v/(k+'.csv'),index=False)
  if k=='single_gene_recovery':assert len(d)==(31 if label=='repeat' else 62) and d.confirmed.all()
 y=pd.concat([read(f).assign(sigma=f.stem[3:]) for f in sorted(m.glob('*/fit*.csv'))],ignore_index=True)
 y.loc[y.gene=='GPX3'].to_csv(v/'GPX3_fits.csv',index=False)
 refs=[];foldcsv=read(v/'gene_folds.csv')
 for p in pkgs:
  tab=foldcsv[foldcsv.pkg==p].set_index('gene_id')
  for k in range(K):
   path=m/'references'/(tag(p,k)+'.npz')
   t=np.load(path);ix=t['index'];tra=t['training'];assert np.array_equal(ix,np.flatnonzero(tab.fold.values!=k))
   assert p=='W1' or all(partition(x)!=partition(p) for x in tra)
   assert (t['n']>0).all() and t['n'].sum()==len(t['ids'])
   refs.append(dict(pkg=p,fold=k,training=' '.join(tra),n_cells=len(t['ids']),genes=len(ix),classes=len(t['n']),median=float(t['med']),digest=digest(path)))
 pd.DataFrame(refs).to_csv(v/'references.csv',index=False)
 print(label,len(refs),'validated')
if __name__=='__main__':
 for arg in sys.argv[1:] or ['original','repeat']:gather(arg)
