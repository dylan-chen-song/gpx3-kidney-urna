import sys,numpy as np,csv,json,io,subprocess,tarfile,re
from PIL import Image
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
root=Path(sys.argv[1]);w=Path(sys.argv[2]);p=Path('source');p.mkdir(exist_ok=True)
R=list(csv.DictReader(open('candidates.csv')));sub={r['FOV']:r['sample'] for r in csv.DictReader(open('subjects.csv'))}
old={r['FOV'] for r in csv.DictReader(open('prior.csv'))}
ids=[]
for slide in '1234':
 used=set()
 for i in sorted(range(len(R)),key=lambda k:-int(R[k]['area'])):
  r=R[i];f=r['FOV']
  if f in old or f in used or f[0]!=slide or float(r['membrane'])<.70 or float(r['nucleus'])<.60:continue
  used.add(f);ids.append(i)
  if len(used)==5:break
assert len(ids)==20
sel=[]
for ix,i in enumerate(ids):
 r=R[i];x=int(r['x'])*4;y=int(r['y'])*4
 sel.append([f'T{ix+33:02}',r['FOV'],sub[r['FOV']],x,y,round(int(r['area'])*(.120280945*4)**2,2),i])
with open('regions.csv','w') as f:
 o=csv.writer(f);o.writerow('id FOV sample center_x center_y candidate_dark_area_um2 candidate_row_zero_based'.split());o.writerows(sel)
def one(k):
 needed={r[1] for r in sel if r[1].startswith(str(k))}
 archive=root/'gpx3_spatial_data/Calgary_GSE325587'/f'GSE325587_RawMorphologyImages_slide{k}A.tar.gz'
 with subprocess.Popen(['gzip','-dc',str(archive)],stdout=subprocess.PIPE) as proc:
  with tarfile.open(fileobj=proc.stdout,mode='r|',bufsize=2**20) as tf:
   for f in tf:
    q=re.search(r'/Upfront staining/[^/]*_F(\d+)\.TIF$', f.name,re.I)
    if not q:continue
    key=f'{k}A_{int(q[1]):03d}'
    if key not in needed:continue
    im=Image.open(io.BytesIO(tf.extractfile(f).read()))
    arrays={}
    for i,c in [(2,'g'),(4,'b')]:
     im.seek(i);v=np.asarray(im);assert np.array_equal(np.rint(v.reshape(1064,4,1064,4).mean(axis=(1,3))),np.load(w/(key+'_raw.npz'))[c])
     arrays[c]=v
    np.savez(p/(key+'.npz'),**arrays)
    needed.remove(key);print(key,len(needed),flush=True)
    if not needed:break
  if not needed:proc.terminate()
 assert not needed,needed
with ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(one,[1,2,3,4]))
