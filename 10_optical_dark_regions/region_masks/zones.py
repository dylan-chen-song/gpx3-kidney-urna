from pathlib import Path
import numpy as np,scipy.ndimage as nd,sys,csv,base64,json
root=Path(sys.argv[1]);w=Path(sys.argv[2]);out=Path('zones');out.mkdir(exist_ok=True)
for r in csv.DictReader(open('regions.csv')):
 f=r['FOV'];x=int(r['center_x'])//4;y=int(r['center_y'])//4;z=np.load(w/(f+'_raw.npz'))
 def norm(m):
  lo,hi=np.percentile(m,[2,90]);return np.clip((m-lo)/(hi-lo),0,1.65).astype('f')
 g=nd.gaussian_filter(norm(z['g'].astype('f')),1.6);b=nd.gaussian_filter(norm(z['b'].astype('f')),1.4)
 low=nd.binary_opening(nd.binary_closing((g<.2)&(b<.22),iterations=3),iterations=4)
 lab,n=nd.label(low)
 p=np.zeros_like(low)
 for i,(sy,sx) in enumerate(nd.find_objects(lab),1):
  if (sy.start+sy.stop)//2==y and (sx.start+sx.stop)//2==x:
   v=nd.binary_fill_holes(lab==i)
   if abs(v.sum()*(.120280945*4)**2-float(r['candidate_dark_area_um2']))<.02:p=v;break
 assert p.sum()>0
 # Pixels classified by physical distance to the dark region on the original review grid
 rad=nd.distance_transform_edt(~p)*.120280945*4
 core=nd.distance_transform_edt(p)*.120280945*4>3
 band=(rad>0)&(rad<=10)
 u=np.zeros(p.shape,dtype='uint8');u[p]=1;u[core]=2;u[band]=3
 np.save(out/(f+'.npy'),u)
