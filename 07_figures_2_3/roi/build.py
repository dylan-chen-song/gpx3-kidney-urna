"""Read the two frozen releases and produce a separate, read-only display cache."""
import json,re,os,base64,hashlib,csv,shutil,sys,io,threading
from pathlib import Path as P
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter,map_coordinates
from skimage.measure import find_contours
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
ROOT=P(__file__).resolve().parents[1]; PR=ROOT.parent
A=PR/'GPX3_R345_TroutPy_v2'; B=PR/'GPX3_allgenes_diffusion'; D=PR/'TubuleStudio/data'
smoke='--smoke' in sys.argv
out=ROOT/'smoke' if smoke else ROOT
for n in ('data','qc','archive'): (out/n).mkdir(exist_ok=True,parents=True)
N=4256; PX=.120280945; G=989;H=171
manifest={r:pd.read_csv(r/'manifest.csv').set_index('path').sha256.to_dict() for r in (A,B)}
sources={}
def checked(path):
 data=path.read_bytes();sha=hashlib.sha256(data).hexdigest()
 for r in (A,B):
  if path.is_relative_to(r):
   assert manifest[r][str(path.relative_to(r))]==sha,path
 sources[str(path.relative_to(PR))]=[len(data),sha];return data
def table(p):return pd.read_csv(io.BytesIO(checked(p)))
def jread(p):return json.loads(checked(p))
def dump(p,d):p.write_text(json.dumps(d,ensure_ascii=False,separators=(',',':')))
plan=jread(B/'plan.json');a=plan['primary']
assert (plan['seed'],plan['folds'],a['width'],a['sigma'],a['background'],a['quantile'],a['weight'])==(12,10,3,2,.4,.1,'assigned transcripts')
for r,f in [(A,'cosmx'),(B,'base'),(B,'blocks'),(B,'states'),(B,'maps'),(B,'train')]:checked(r/'src'/f'{f}.py')
folds=table(B/'qc/gene_folds.csv'); units=table(B/'inputs/ref/unit_counts.csv').set_index('unit')
ref=table(B/'inputs/ref/QC.csv').set_index(['pkg','fov'])
refgp=pd.read_parquet(io.BytesIO(checked(A/'results/GPX3_points.parquet')),columns=['pkg','unit','FOV','source_row','x','y','original'])
groupref=table(B/'results/GPX3_by_unit.csv').query("study=='Calgary' and level=='sample_group' and branch=='legacy' and model=='fold' and gene=='GPX3'").set_index(['pkg','unit'])
assert len(groupref)==17
keys=['total','assigned','outside','cell','other','unscored']
truth=[[66,141395,86527,54868,24450,30286,132],[57,105421,58275,47146,17103,29666,377],[65,153613,78667,74946,38479,36302,165],[61,85755,45019,40736,10473,30229,34]]
def edgegrid():
 s=np.arange(H+1)*3; w=np.diff(np.minimum(s,N*PX))/3
 return np.outer(w,w)
def smooth(v):return gaussian_filter(v.astype('f8'),2/3,mode='constant',cval=0)
area=edgegrid();den=smooth(area)
def density(arr,d,k):
 valid=(arr.g>0)&(arr.g<G)&(arr.e<2);sub=arr[valid]
 xx=(sub.x.astype('f8')*PX/3).astype(int);yy=(sub.y.astype('f8')*PX/3).astype(int)
 flat=xx+H*yy
 c=np.bincount(flat,minlength=H*H).reshape(H,H);co=np.bincount(flat[sub.e==1],minlength=H*H).reshape(H,H)
 assert c.sum()==len(sub)
 z=smooth(c)/den
 np.savez_compressed(out/'archive'/f'{k}.npz',counts=c.astype('u4'),ninside=(c-co).astype('u4'),noutside=co.astype('u4'),area_fraction=area,density=z.astype('f4'),outside_xy=np.stack([arr.x[(arr.g==0)&(arr.e==1)],arr.y[(arr.g==0)&(arr.e==1)]],1).astype('u2'))
 # Full-field interpolation of the smoothed grid. Edge pixels use the nearest cell centre.
 q=(np.arange(2128)*2+1)*PX/3-.5
 zz=map_coordinates(z,np.meshgrid(q,q,indexing='ij'),order=1,mode='nearest')
 stops=[0,2,5,10,20,35,50,65];rgb=np.array([[9,16,31],[16,29,53],[24,48,76],[33,76,101],[45,116,129],[83,161,157],[164,205,165],[252,236,168]])
 lut=np.stack([np.interp(np.arange(6501)/100,stops,row) for row in rgb.T],axis=1).round().astype('u1')
 Image.fromarray(lut[np.rint(np.clip(zz,0,65)*100).astype('i4')]).save(d/'density.jpg',quality=97,subsampling=0)
 contours=[]
 for t in stops[1:-1]:
  lines=find_contours(np.pad(z,1,mode='edge'),t)
  contours.append(''.join('M'+'L'.join('%.2f %.2f'%(x,y) for x,y in (line[:,::-1]-.5)*3/PX) for line in lines))
 dump(d/'lines.json',contours)
 return int(c.sum()),int(co.sum())
def single(r):
 f=r.fov;sample=r.sample;k=f'{pkg[1]}A_{f:03}';d=out/'data'/k;d.mkdir(exist_ok=True)
 assert ref.loc[(pkg,f),'sample']==sample and (r.width,r.height,r.pixel_um,r.GPX3_oob)==(N,N,PX,0)
 path=A/'intermediate'/pkg
 arr=np.load(io.BytesIO(checked(path/f'{f}.npy'))).view(np.recarray)
 assert len(arr)==r.points and (arr.e==2).sum()==r.oob
 gp=arr[arr.g==0];un=gp[gp.e==1];x=gp.x.astype(int);y=gp.y.astype(int)
 assert np.all(gp.e<2) and np.all((x>=0)&(x<N)&(y>=0)&(y<N)) and np.all(x==gp.x) and np.all(y==gp.y)
 assert len(gp)==r.GPX3_n and len(un)==r.GPX3_out
 if k=='2A_010':assert (len(gp),len(un))==(604,257)
 raw=checked(D/f'{k}_mask.js');token=re.fullmatch(rb'maskReady\("'+k.encode()+rb'","([a-zA-Z0-9+/=]+)"\);\s*',raw);assert token,k
 packed=base64.b64decode(token[1],validate=True);runs=np.frombuffer(packed,dtype='<u4').reshape(-1,2)
 ends,ids=runs.T;lengths=np.diff(ends.astype('i8'),prepend=0)
 assert (lengths>0).all() and ends[-1]==N*N and 1<ids.max()<65536
 labels=np.repeat(ids.astype('u2'),lengths).reshape(N,N)
 binary=labels>0;area_px=int(binary.sum())
 assert area_px==r.mask_area_px and np.array_equal(np.packbits(binary),np.load(io.BytesIO(checked(path/f'mask{f}.npz')))['mask'].ravel())
 assert np.array_equal(binary[y,x],gp.e==0)
 (d/'labels.rle').write_bytes(packed)
 edge=np.zeros_like(binary);edge[1:]|=labels[1:]!=labels[:-1];edge[:,1:]|=labels[:,1:]!=labels[:,:-1]
 im=Image.fromarray(edge.astype('u1'),'P');im.putpalette([0,0,0,216,248,248]);im.save(d/'outline.png',bits=1,transparency=0,compress_level=2)
 meta=jread(D/f'{k}_up.json');align=jread(D/f'{k}_alignment.json')['up']
 assert meta['prefix']==k+'_up' and meta['kit'][2]=='CD298_B2M' and meta['kit'][4]=='DNA' and max(abs(v) for v in align[:2])<=.125
 for ch,src in [('optical',k+'.jpg'),('membrane',k+'_up_2.'+meta['ext']),('dapi',k+'_up_4.'+meta['ext'])]:
  buf=checked(D/src);im=Image.open(io.BytesIO(buf));im.load();assert im.size==(N,N)
  (d/(ch+P(src).suffix)).write_bytes(buf)
 pv=target.loc[un.row];assert (pv.fov==f).all() and (pv.unit==sample).all()
 codes=np.zeros(len(gp),'u1');codes[gp.e==1]=pv.code
 assert ((codes==0)==(gp.e==0)).all() and np.isin(codes,[0,1,2,3]).all()
 old=oldgroups[f];assert (old.unit==sample).all() and (old.original=='mask_out').all()
 ox=old.x.to_numpy()/PX;oy=old.y.to_numpy()/PX
 assert np.allclose(ox,ox.round(),rtol=0,atol=1e-4) and np.allclose(oy,oy.round(),rtol=0,atol=1e-4)
 assert np.array_equal(np.sort(oy.round()*N+ox.round()),np.sort(un.y.astype('i8')*N+un.x.astype('i8')))
 assert np.array_equal(old.source_row,un.row[np.argsort(un.row)]) and np.array_equal(np.c_[ox.round(),oy.round()],np.c_[un.x,un.y][np.argsort(un.row)])
 npairs=np.stack([x,y,gp.e,codes,gp.row,labels[y,x]],1).tolist()
 dump(d/'points.json',[[a,b,1-e,c or None,row,cell] for a,b,e,c,row,cell in npairs])
 pts=pd.DataFrame(dict(pkg=pkg,key=k,fov=f,sample=sample,row=gp.row,x=x,y=y,g=gp.g,e=gp.e,cell_id=labels[y,x],r2=pd.array([v or None for v in codes.tolist()],dtype='Int8')))
 othern,otherout=density(arr,d,k)
 unique=len(np.unique(x+N*y));ununiq=len(np.unique(un.x.astype('i8')+N*un.y.astype('i8')))
 stats=dict(zip(keys,[len(gp),len(gp)-len(un),len(un),*map(int,np.bincount(codes,minlength=4)[1:])]))
 item=dict(key=k,pkg=pkg,slide=k[:2],fov=f,sample=sample,ext=meta['ext'],shift=align[:2],threshold=float(thr.loc[sample,'T']),**stats)
 qc=dict(**item,mask_area=area_px,records=len(arr),oob=r.oob,gp_oob=0,other_mrna=othern,other_mrna_out=otherout,duplicate_extra=len(gp)-unique,duplicate_out_extra=len(un)-ununiq,matched=len(un),missing=0,registration=True,mask_ok=True,coords_ok=True,block_ok=True,upfront=meta['member'])
 print(k,stats,flush=True)
 return item,qc,pts
items=[];checks=[];pt=[];groups=[];slides=[]
for i in ([2] if smoke else range(1,5)):
 pkg='C'+str(i);path=B/'intermediate'/pkg;regs=table(A/f'qc/{pkg}_registration.csv')
 rn=units.loc[f'Slide{i}A'];assert rn.detected==G
 names=checked(B/'inputs/names'/pkg).decode().splitlines();ff=folds[folds.pkg==pkg].sort_values('gene_id')
 assert names[0]=='GPX3' and names[:G]==ff.gene.tolist() and ff.iloc[0].fold==3
 thr=table(path/'threshold_2_3.csv').query("weight=='tx'").set_index('unit')
 ext=np.load(io.BytesIO(checked(path/'exterior.npz')));codes=np.load(io.BytesIO(checked(path/'calls2.npz')))['bio']
 g=ext['g'];bi=g<G;assert len(codes)==bi.sum();gp=g[bi]==0;row=ext['row'][bi][gp];code=codes[gp]
 blocks=pd.read_parquet(io.BytesIO(checked(path/'blocks.parquet'))).iloc[ext['block'][bi][gp]].reset_index(drop=True)
 target=blocks.assign(row=row,code=code).set_index('row',verify_integrity=True)
 sc=np.load(io.BytesIO(checked(path/'scores_2_3.npz')));take=sc['g']==0;ix=sc['row'][take]
 assert len(ix)==len(target)==len(np.unique(ix)) and np.array_equal(sc['state'][take,0],target.loc[ix].code) and np.array_equal(sc['fov'][take],target.loc[ix].fov)
 oldgroups={int(k):m.sort_values('source_row') for k,m in refgp[refgp.pkg==pkg].groupby('FOV')}
 if smoke:regs=regs[regs.fov==10]
 with ThreadPoolExecutor(4) as pool:results=list(pool.map(single,regs.itertuples()))
 for a,b,c in results:items.append(a);checks.append(b);pt.append(c)
 df=pd.DataFrame([v[1] for v in results]);points=pd.concat([v[2] for v in results])
 assert points.row.is_unique
 if smoke:continue
 assert np.array_equal(np.sort(points.loc[points.e==1,'row']),np.sort(row))
 assert [len(df),*df[keys].sum().tolist()]==truth[i-1]
 assert (df.other_mrna.sum(),df.other_mrna_out.sum())==(rn.other_n,rn.other_out)
 slides.append(dict(slide=f'{i}A',fields=len(df),**df[keys].sum().to_dict(),ok=True))
 for sample,sub in df.groupby('sample'):
  r=groupref.loc[(pkg,sample)];ss=sub[keys].sum().to_dict()
  assert list(ss.values())==[r.total,r.total-r.outside,r.outside,r.C,r.O,r.U]
  groups.append(dict(pkg=pkg,sample=sample,fields=len(sub),**ss,ok=True,reference='GPX3_by_unit.csv/legacy/fold/sample_group'))
if not smoke:assert len(groups)==17 and len(items)==249
dump(out/'data/index.json',dict(fields=items,groups=groups,slides=slides))
pd.concat(pt).to_csv(out/'qc/points.csv.gz',index=False)
for k,v in [('fov',checks),('groups',groups),('slides',slides)]:pd.DataFrame(v).to_csv(out/f'qc/{k}.csv',index=False,encoding='utf-8-sig')
pd.DataFrame([[p,*a] for p,a in sorted(sources.items())],columns=['source','bytes','sha256']).to_csv(out/'qc/sources.csv',index=False)
print('OK',slides)
