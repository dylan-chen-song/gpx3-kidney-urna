import sys, io, glob, re, tarfile, numpy as np, pandas as pd
from PIL import Image
s=sys.argv[1]
df=pd.read_csv(s+'.csv',header=None,usecols=[0,4,5,7],dtype={7:'category'})
print(s,(df[7]=='GPX3').sum(),file=sys.stderr)
assert (df[7]=='GPX3').sum()==[0,141395,105421,153613,85755][int(s)]
with tarfile.open(glob.glob(__import__('os').environ['CALGARY']+'/*CellLabels_slide'+s+'A*gz')[0],'r|gz') as tf:
 for m in tf:
  if not m.name.endswith('.tif'):continue
  f=int(re.search(r'F(\d+)\.tif',m.name).group(1))
  a=np.asarray(Image.open(io.BytesIO(tf.extractfile(m).read())))
  assert a.shape==(4256,4256) and a.dtype==np.uint16
  t=df[df[0]==f]
  x=np.floor(t[4].to_numpy()).astype(int);y=4255-np.floor(t[5].to_numpy()).astype(int)
  genes=np.array(['GPX3','LRP2','SLC5A2','SLC5A12','SPP1','S100A6','PIEZO2','CD24','MTRNR2L1','IL11','MIF','NEAT1','HSPB1','VTN'])
  ids=pd.Index(genes).get_indexer(t[7])
  assert ids.min()>=0
  ok=(x>=0)&(x<4256)&(y>=0)&(y<4256)
  pts=np.column_stack([y[ok],x[ok],ids[ok]]).astype(np.int32)
  out=sys.stdout.buffer
  out.write(np.array([f,len(pts)],np.int32).tobytes());out.write(pts.tobytes());out.write(a.tobytes())
