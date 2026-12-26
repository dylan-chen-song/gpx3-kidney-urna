import numpy as np,sys,json,csv,base64
from pathlib import Path
from collections import defaultdict
w=Path(sys.argv[1]);root=Path(sys.argv[2])
regions=list(csv.DictReader(open('regions.csv')))
def parts(hit,a,b):
 return [int(hit.sum()),int((hit&a&b).sum()),int((hit&~a&b).sum()),int((hit&a&~b).sum()),int((hit&~a&~b).sum())]
measures=[];fovs=[];pairs=defaultdict(list);pts={}
for f in sorted(set(r['FOV'] for r in regions)):
 rows=[r for r in regions if r['FOV']==f];don=rows[0]['sample']
 t=np.fromfile(w/'gdata'/(f+'.bin'),dtype=[('x','<u2'),('y','<u2'),('code','u1'),('off','u1')])
 x=t['x'].astype(int);y=t['y'].astype(int)
 old=t['off']==0;lab=np.load('labels/'+f+'.npy');nuc=np.load('labels/'+f+'_nuc.npy')
 ix=((np.arange(4256)+.5)*1024/4256).astype(int)
 new=lab[ix[y],ix[x]]>0
 pair=np.frombuffer(base64.b64decode(json.loads('['+(root/'TubuleStudio/data'/(f+'_mask.js')).read_text()[10:-2]+']')[1]),dtype='<u4').reshape(-1,2)
 m=np.repeat(pair[:,1],np.diff(np.r_[0,pair[:,0]])).reshape(4256,4256)
 assert np.array_equal(m[y,x]>0,old)
 z=lab[ix[:,None],ix]
 fovs.append([f,don,len(np.unique(m))-1,lab.max(),nuc.max(),(m>0).mean(),(z>0).mean(),np.mean((m==0)&(z>0)),np.mean((m>0)&(z==0))])
 gp=t['code']==0; block=y//532*8+x//532
 C=np.bincount(((block*15+t['code'])*2+(~old))*2+(~new),minlength=64*15*4).reshape(64,15,2,2);pairs[don].append(C)
 def assess(s,mask):
  for name,p in [('GPX3',gp),('Other',~gp),('Ten_pooled',(t['code']>=1)&(t['code']<=10))]:
   measures.append([s,f,don,name,*parts(mask&p,old,new)])
 assess('FOV',np.ones(len(t),bool))
 for r in rows:
  j=r['id'];L=960 if j.startswith('T') else 544
  xx=x-int(np.clip(int(r['center_x'])-L//2,0,4256-L));yy=y-int(np.clip(int(r['center_y'])-L//2,0,4256-L))
  inside=(xx>=0)&(xx<L)&(yy>=0)&(yy<L);assess(j,inside)
  pick=inside&gp;pts[j]=np.stack([xx[pick],yy[pick],old[pick],new[pick]],axis=1).astype(int).tolist()
  if j.startswith('A'):
   d=np.load(w/('local'+str(int(j[1:]))+'.npz'));xx=x-int(d['x0']);yy=y-int(d['y0']);ok=(xx>=0)&(xx<576)&(yy>=0)&(yy<576)
   ring=(d['d']>0)&(d['d']*.120280945<=10)&d['ok'];ok[ok]=ring[yy[ok],xx[ok]];assess(j+'_ring10',ok)
def save(n,col,rows):
 with open(n+'.csv','w') as f:
  o=csv.writer(f);o.writerow(col.split());o.writerows(rows)
save('counts','scope FOV donor group total both_in gained lost both_out',measures)
save('qc','FOV donor old_objects new_objects new_nuclear old_area_frac new_area_frac gain_area_frac loss_area_frac',fovs)
Path('points.json').write_text(json.dumps(pts))
paired=[]
for donor,cs in sorted(pairs.items()):
 C=np.concatenate(cs);g=C[:,0];a=g.sum((1,2))
 for name,refs in [('other',[C[:,1:].sum(1)]),('ten',[C[:,i] for i in range(1,11)])]:
  stats=[]
  for r in refs:
   b=r.sum((1,2));ok=(a>0)&(b>0)
   assert ok.any()
   G=g[ok].sum(0)/a[ok].sum()
   R=(r[ok]*(a[ok]/b[ok])[:,None,None]).sum(0)/a[ok].sum()
   stats.append([a[ok].sum()/a.sum(),G[1].sum(),R[1].sum(),(G-R)[1].sum(),G[:,1].sum(),R[:,1].sum(),(G-R)[:,1].sum()])
  paired.append([donor,name,*np.mean(stats,axis=0)*100])
save('donor','donor baseline coverage_pct old_GP old_ref old_delta_pp new_GP new_ref new_delta_pp',paired)
for name in ('other','ten'):
 a=np.array([r[2:] for r in paired if r[1]==name]);print(name,len(a),a.mean(0),(a>0).sum(0))
for name in ('GPX3','Other','Ten_pooled'):
 print(name,np.array([r[4:] for r in measures if r[0]=='FOV' and r[3]==name]).sum(0))
print(np.array([r[5:] for r in fovs]).mean(0))
np.savez_compressed('blocks.npz',**{k:np.stack(v).astype('i4') for k,v in pairs.items()})
