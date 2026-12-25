from classify import *
def run(p):
 d=root/p;G=ng[p];out=[];cal=[];reg=[]
 for u in groups(p):
  fs=[f for f in fieldlist(p) if group(p,f)==u];base=meta(p,u)
  scores={};ext={};foldstat=np.zeros((10,3,3),dtype='i8')
  for f in fs:
   a=get(p,f);ext[f]=a[a.e>0];t=ext[f]
   slots=np.zeros(len(t),dtype=[('s','f4'),('flag','u1'),('state','u1',(4,)),('hit','u1')]).view(np.recarray);scores[f]=slots
   for j,z in enumerate([a,t]):
    which=np.where(z.g==0,0,np.where(z.g<G,1,2))
    foldstat[:,:,j]+=np.bincount(z.fold*3+which,minlength=30).reshape(10,3)
  for fold in range(10):
   t,rows,chunks,vals=evaluate(p,fs,3,2.5,'main',fold,(.4,),(10,5,20),('grid','tx'),ext)
   cal.extend([{**base,**v} for v in rows])
   for f,ix,b,s,flag,a in chunks:
    q=scores[f];q.hit[ix]+=1;q.s[ix]=s;q.flag[ix]=flag
    for k,key in enumerate([('grid',10),('tx',10),('grid',5),('grid',20)]):q.state[ix,k]=label(s,flag,.4,t[.4,*key])
    good=flag==0;which=np.where(a.g==0,0,np.where(a.g<G,1,2))
    foldstat[fold,:,2]+=np.bincount(which[good],minlength=3)
   del vals,chunks
  for f in fs:
   q=scores[f];a=ext[f];assert np.all(q.hit==1) and np.all(q.state>0)
   save(d/f'hold{f}.npz',row=a.row,fold=a.fold,S=q.s,flag=q.flag,state=q.state)
   for kind,m in [('GPX3',a.g==0),('reference',(a.g>0)&(a.g<G)),('negative',a.g>=G)]:
    rg=np.bincount(q.flag[m],minlength=7);reg.append(dict(**base,FOV=f,kind=kind,valid=rg[0],low=rg[1]+rg[4],zero_vector=rg[2],invalid_score=rg[3],outside_support=rg[5],out_of_bounds=rg[6]))
  for i in range(10):
   for j,name in enumerate(['GPX3','reference','negative']):
    total,extn,valid=foldstat[i,j]
    out.append(dict(**base,fold=i,kind=name,total=total,assigned=total-extn,external=extn,valid_external=valid,U=extn-valid,coverage=valid/extn if extn else np.nan,scored_once=extn,duplicate=0,unwritten=0))
  log('holdout',p,u)
 pd.DataFrame(out).to_csv(d/'R5_folds.csv',index=False);pd.DataFrame(cal).to_csv(d/'R5_thresholds.csv',index=False);pd.DataFrame(reg).to_csv(d/'R5_missing.csv',index=False)
if __name__=='__main__':
 for p in sys.argv[1:] or pkgs:
  if (root/p/'R5_missing.csv').exists():continue
  while not mpath(p,fieldlist(p)[-1],3,2.5,9,'main').exists():time.sleep(2)
  run(p)
 for k in ['R5_folds','R5_thresholds','R5_missing']:
  pd.concat([pd.read_csv(root/p/(k+'.csv'),dtype={'unit':str,'slide':str}) for p in pkgs]).to_csv('qc/'+k+'.csv',index=False)
