import numpy as np,sys, csv, scipy.ndimage as ndi
s=sys.argv[1]
file=sys.stdin.buffer
def read(n):
 a=bytearray(n)
 if not file.readinto(a):return None
 return a
with open('result'+s+'.csv','w') as r:
 w=csv.writer(r);w.writerow(['s','f','cell','g','n','m','au','gp','ref','area','gd','rd','pt'])
 stats=np.zeros(5,int)
 while True:
  b=read(8)
  if b is None:break
  f,l=np.frombuffer(b,np.int32)
  pts=np.frombuffer(read(int(12*l)),np.int32).reshape(-1,3)
  mask=np.frombuffer(read(4256*4256*2),np.uint16).reshape(4256,4256)
  boxes=ndi.find_objects(mask)
  cid=mask[pts[:,0],pts[:,1]]
  stats[:3]+= [1,(pts[:,2]==0).sum(),((cid==0)&(pts[:,2]==0)).sum()]
  order=np.argsort(cid);srt=cid[order]
  idx=np.r_[0,np.flatnonzero(np.diff(srt))+1,len(srt)]
  for i,j in zip(idx[:-1],idx[1:]):
   k=srt[i]
   if k==0:continue
   y,x=boxes[k-1]
   if min(x.start,y.start)==0 or max(x.stop,y.stop)==4256:continue
   v=pts[order[i:j]];g=v[:,2];n=(g==0).sum()
   if not n or n==len(g):continue
   patch=mask[y.start-1:y.stop+1,x.start-1:x.stop+1]==k
   dsq=np.rint(ndi.distance_transform_edt(patch)**2).astype(int)
   d=dsq[v[:,0]-y.start+1,v[:,1]-x.start+1]
   assert (d>0).all()
   area=(dsq[patch]<=(1.08/.120280945)**2).mean()
   a=d[g==0];sa=np.sort(a)
   gs=np.unique(g)[1:]
   pt=(gs<=3).sum()
   stats[3:]+=[1,n]
   for h in gs:
    b=d[g==h]
    au=(np.searchsorted(sa,b,'left').sum()+np.searchsorted(sa,b,'right').sum())/(2*n*len(b))
    w.writerow([s,f,k,h,n,len(b),au,(a<=80).mean(),(b<=80).mean(),area,np.sqrt(a).mean()*.120280945,np.sqrt(b).mean()*.120280945,pt])
 print(s,stats,file=sys.stderr)
