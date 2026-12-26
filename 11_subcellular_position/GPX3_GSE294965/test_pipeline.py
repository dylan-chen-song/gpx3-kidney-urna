"""Regression checks. All transcripts in this file are artificial."""
from process import *
def test():
 import process
 base=Path.cwd()
 with tempfile.TemporaryDirectory() as td:
  os.chdir(td)
  try:
   Path('sprawl').symlink_to(base/'sprawl');Path('wheel').symlink_to(base/'wheel')
   pkg='X0';folder=Path('cache',pkg);folder.mkdir(parents=True)
   Path('stats',pkg).mkdir(parents=True);out.mkdir()
   (folder/'genes.txt').write_text('\n'.join(genes)+'\n')
   b=[];t=[]
   for i in range(N):
    cid=f'c{i}'
    for x,y in [(0,0),(10,0),(10,10),(0,10),(0,0)]:b.append([cid,x,y])
    for g,x,y,n in [('GPX3',.1,3,0),('GPX3',.2,5,0),('LRP2',4.,4,1),('LRP2',5.,5,1),('SLC5A2',5.,6,1),('CUBN',1.,2,0)]:
     t.append([cid,x,y,g,20,n])
   t.extend([['UNASSIGNED',0.,5,'GPX3',25,0],['c0',1.,5,'GPX3',19,0],['c0',4.,4,'fake_control',30,1]])
   pd.DataFrame(b,columns='cell_id vertex_x vertex_y'.split()).to_parquet('b')
   pd.DataFrame(t,columns='cell_id x_location y_location feature_name qv overlaps_nucleus'.split()).to_parquet('t')
   cell=poly_input(folder,'b')
   i,j,x,y,hit=tx_input(folder,'t',cell,None)
   assert np.all(hit==2)
   h=hi(i,j,x,y,hit);ss=[];qq=[]
   for mode in [0,3]:
    s,q=spatial(pkg,hit,mode)
    assert int(q.kept.iloc[0])==N*6 and int(q.inside.iloc[0])==6*N
    ss.append(s);qq.append(q)
   for slide in meta.index:
    for df,n in [(h,'hi'),(pd.concat(ss),'sp'),(pd.concat(qq),'qc')]:df.to_csv(out/(slide+'_'+n+'.csv'),index=False)
   sumup(list(meta.index))
   g=pd.read_csv(out/'GPX3_SPRAWL.csv');u=pd.read_csv(out/'GPX3_HiVis.csv')
   assert np.allclose(g[g.metric=='Peripheral'].score,0.8)
   assert np.allclose(u.excess_pp,50) and (u.FC>1).all() and (u.nuc==0).all()
   assert len(u)==33 and len(g)==264
   print('PASS. Artificial transcripts only. 2 modes, 3 scopes, 9 artificial units, all9 and linked8, 480 genes.')
  finally:os.chdir(base)
if __name__=='__main__':test()
