from train import *
def build(p):
 d=P('intermediate')/p
 if (d/'exterior.npz').exists():return
 G=ng[p];L=len(genes(p));blocks=[];nn=[];yy=[];obs=[];st=0
 for f in fieldlist(p):
  a=get(p,f);x,y=grid(p,a,64);sx=x.min();sy=y.min();nx=x.max()-sx+1
  key=(y-sy)*nx+x-sx;z=np.flatnonzero(np.bincount(key));ii=np.empty(z.max()+1,'i4');ii[z]=np.arange(len(z));b=ii[key];del x,y,ii,key
  blocks.append(pd.DataFrame(dict(unit=group(p,f),fov=f,bx=z%nx+sx,by=z//nx+sy)))
  outx=a.e>0;ix=np.flatnonzero(outx);g=a.g[ix];t=np.load(d/f'dist{f}.npz')
  bio=g<G
  assert np.array_equal(t['row'],a.row[ix[bio]]) and np.array_equal(t['g'],g[bio])
  dist=np.full(len(g),np.nan);dist[bio]=t['distance']
  obs.append((a.row[ix],g,st+b[ix],dist))
  def mat(key):
   assert len(z)*L<2**31
   arr=np.bincount(key,minlength=len(z)*L).reshape(len(z),L).astype('i4')
   return sp.csr_matrix(arr)
  nn.append(mat(b*L+a.g));yy.append(mat(b[ix]*L+g));st+=len(z)
 n=sp.vstack(nn,format='csr');y=sp.vstack(yy,format='csr');del nn,yy
 assert (n-y).min()>=0
 for m,refcol in [(n,'GPX3_n'),(y,'GPX3_out')]:assert m[:,0].sum()*units.loc[pkgunit[p],'multiplicity']==units.loc[pkgunit[p],refcol]
 pd.concat(blocks,ignore_index=True).to_parquet(d/'blocks.parquet',index=False)
 sp.save_npz(d/'n.npz',n);sp.save_npz(d/'y.npz',y)
 save(d/'exterior.npz',**{k:np.concatenate(v) for k,v in zip(['row','g','block','dist'],zip(*obs))})
 log(p,n.shape,n.sum(),y.sum())
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(2) as pool:list(pool.map(build,pkgs))
