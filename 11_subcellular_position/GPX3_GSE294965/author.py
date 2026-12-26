from conditional import *
root=base/'gpx3_spatial_data'
refs=Path('ref/author')
check=pd.read_csv(refs/'GPX3_SPRAWL.csv').query("level=='package' and scope=='PT' and metric=='Peripheral'").set_index('unit')
def run(s,fn):
 f=next(root.glob('*/'+fn));panel=pd.Index((refs/(s+'.txt')).read_text().splitlines())
 labs=pd.read_csv(refs/(s+'.csv.gz'))
 ids=pd.Index(labs.fov*100000+labs.id)
 assert ids.is_unique
 p=next(q for q in f.parent.glob('*polygons.csv.gz') if q.name[:-len('polygons.csv.gz')].rstrip('-_')==f.name[:-len('_tx_file.csv.gz')])
 t=pd.read_csv(p,usecols=['fov','cellID','x_local_px','y_local_px'])
 l=ids.get_indexer(t.fov*100000+t.cellID);sel=l>=0
 key,idx=pd.factorize(l[sel]);assert (np.diff(key)>=0).all()
 starts=np.r_[0,np.cumsum(np.bincount(key))].astype('i')
 X,Y=[np.ascontiguousarray(t[q].to_numpy()[sel],dtype='d') for q in ['x_local_px','y_local_px']]
 del t
 cells=ids[idx];samples=labs['sample'].to_numpy()[idx];chunks=[]
 for a in pd.read_csv(f,usecols=['fov','cell_ID','x_local_px','y_local_px','target','CellComp'],chunksize=700000,dtype={'target':'category','CellComp':'category'}):
  i=cells.get_indexer(a.fov*100000+a.cell_ID);keep=(i>=0)&a.target.isin(panel).to_numpy()
  b=a[keep]
  assert b.CellComp.isin(['Nuclear','Cytoplasm','Membrane']).all()
  chunks.append((i[keep],b.x_local_px.to_numpy(),b.y_local_px.to_numpy(),(b.target=='GPX3').to_numpy().astype('i')+2*(b.CellComp=='Nuclear').to_numpy()+4*(b.CellComp=='Membrane').to_numpy()))
 ids,x,y,flags=[np.concatenate(k).astype(typ,copy=False) for k,typ in zip(zip(*chunks),'iddi')]
 del chunks
 rows=[]
 for side in ['nonN','cyto']:
  b=(flags<4) if side=='cyto' else np.ones(len(flags),bool)
  res=np.zeros((len(cells),2,2,9))
  args=[starts,X,Y,ids[b],x[b],y[b],flags[b]%4,res]
  assert all(z.flags.c_contiguous for z in args)
  lib.compare(len(cells),int(b.sum()),{'W1':3,'E4':2}.get(s,1),*(z.ctypes.data for z in args))
  for strict in (0,1):
   m,o,g,on,gn,wa,wc,wn,wx=res[:,0,strict,:].T
   if s=='W1':
    assert all((v%2==0).all() for v in [o,g,on,gn])
   a=(o+on)*(g+gn);nn=o*g
   if side=='nonN' and not strict:
    assert (a>0).sum()==check.loc[s,'cells'],(s,(a>0).sum(),check.loc[s,'cells'])
    assert int((g+gn)[a>0].sum())==int(check.loc[s,'spots'])*(2 if s=='W1' else 1)
   expected=conditional_null(o,g,on,gn,wx)
   for sample in np.unique(samples):
    use=(samples==sample)&(nn>0)
    elig=(samples==sample)&(a>0)
    if not elig.any():continue
    rows.append(dict(cohort=s[0],pkg=s,sample=sample,side=side,strict=strict,cells=use.sum(),allEligible_cells=elig.sum(),allEligible_exp=expected[elig].sum(),paired_exp=expected[use].sum(),allEligible_win=(wa[elig]/a[elig]).sum(),all_win=(wa[use]/a[use]).sum(),nonN_win=(wc[use]/nn[use]).sum()))
 pd.DataFrame(rows).to_csv('decomp/author_'+s+'.csv',index=False)
 print(s,'ok',flush=True)
if __name__=='__main__':
 for row in pd.read_csv(refs/'input.csv').itertuples():
  if not Path('decomp/author_'+row.pkg+'.csv').exists():run(row.pkg,row.rawfile)
