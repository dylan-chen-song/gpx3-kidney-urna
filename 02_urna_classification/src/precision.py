from base import *
rows=[]
for p in pkgs[9:]:
 a=get(p,0)
 for k in (3,5,32,64,128):
  z=np.zeros(2,dtype='i8')
  for i in range(0,len(a),1000000):
   b=a[i:i+1000000];x,y=grid(p,b,k)
   z+=[np.sum(x!=np.floor(b.x.astype('f8')/k)),np.sum(y!=np.floor(b.y.astype('f8')/k))]
  rows.append(dict(pkg=p,unit=pkgunit[p],k=k,points=len(a),x_mismatch=z[0],y_mismatch=z[1]))
d=pd.DataFrame(rows);d.to_csv('qc/floor_precision.csv',index=False);print(d[['x_mismatch','y_mismatch']].sum());assert not d.x_mismatch.sum()+d.y_mismatch.sum()
