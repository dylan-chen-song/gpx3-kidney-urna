"""Read the two original upfront channels at full precision; average over 4 x 4 pixels.
Usage: python raw.py project_dir work_dir
"""
import sys,subprocess,json,io,tarfile,re
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from PIL import Image
import numpy as np
root=Path(sys.argv[1]);w=Path(sys.argv[2]);w.mkdir(exist_ok=True,parents=True)
def read_slide(sl):
 arc=root/'gpx3_spatial_data'/'Calgary_GSE325587'/f'GSE325587_RawMorphologyImages_slide{sl}A.tar.gz'
 seen=set()
 with subprocess.Popen(['gzip','-dc',str(arc)],stdout=subprocess.PIPE) as pipe:
  with tarfile.open(fileobj=pipe.stdout,mode='r|',bufsize=2**20) as tf:
   for m in tf:
    j=re.search(r'/Upfront staining/[^/]*_F(\d+)\.TIF$',m.name,re.I)
    if not j or not m.isfile(): continue
    k=f'{sl}A_{int(j[1]):03d}'
    assert k not in seen
    seen.add(k)
    dest=w/f'{k}_raw.npz'
    if dest.exists():continue
    with Image.open(io.BytesIO(tf.extractfile(m).read())) as im:
     desc=json.loads(im.tag_v2[270]);order=desc['ChannelOrder']
     ids={r['Fluorophore']['ChannelId']:r['BiologicalTarget'] for r in desc['MorphologyKit']['MorphologyReagents']}
     assert im.size==(4256,4256) and im.n_frames==5 and ids[order[2]]=='CD298_B2M' and ids[order[4]]=='DNA'
     def avg(page):
      im.seek(page);arr=np.asarray(im)
      return np.rint(arr.reshape(1064,4,1064,4).mean(axis=(1,3))).astype('uint16')
     np.savez(dest,g=avg(2),b=avg(4))
    if len(seen)%20==1:print(k,len(seen),flush=True)
   while pipe.stdout.read(2**20):pass
  assert pipe.wait()==0
 print('Finished',sl,len(seen),flush=True)
 return len(seen)
with ThreadPoolExecutor(max_workers=4) as ex:assert sum(ex.map(read_slide,[1,2,3,4]))==249

