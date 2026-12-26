import csv,subprocess,gzip,shutil,os,sys,tempfile
from pathlib import Path
import numpy as np, pandas as pd, pyarrow.parquet as pq
from get_data import ok,D
from scipy.special import log_ndtr
from scipy.stats import binomtest
from statsmodels.stats.multitest import multipletests
from engine import run
r=Path('ref')
out=Path('localization');out.mkdir(exist_ok=True)
N=24
markers=['LRP2','SLC5A2','SLC5A12']
files=list(csv.DictReader(open(r/'xenium_download_sha256.csv')))
meta=pd.read_csv(r/'experiment_metadata.csv',dtype={'slide_id':str}).set_index('slide_id')
labels=pd.read_csv(r/'feature_filter_membership_ddof0.csv',dtype={'slide':str})
labels=labels[labels.feature_type=='Gene Expression']
genes=pd.Index(sorted(labels.name.unique()))
G=len(genes)
assert G==480 and (genes.get_indexer(markers)>=0).all()
def decode(x):
 if x.dtype==object and len(x) and isinstance(x[0],bytes):return np.char.decode(x.astype('S'),'utf8')
 return x
def table(path):
 t=Path('cache')/path.stem
 with gzip.open(path,'rb') as src,t.open('wb') as f:shutil.copyfileobj(src,f,4*1024**2)
 return t
def write_stem(folder,suffix,x,y,ids,gi):
 rows=np.empty(len(x),dtype='d,d,i,i')
 rows['f0']=x;rows['f1']=y;rows['f2']=ids;rows['f3']=gi
 key=ids%N;order=np.argsort(key,kind='stable')
 for h,v in enumerate(np.split(order,np.cumsum(np.bincount(key,minlength=N))[:-1])):
  with (folder/(str(h)+suffix)).open('ab') as z:rows[v].tofile(z)
def poly_input(folder,path):
 frame=pq.read_table(path,columns=['cell_id','vertex_x','vertex_y']).to_pandas()
 ids,cell=pd.factorize(decode(frame.cell_id.to_numpy()))
 assert np.all(ids>=0) and np.bincount(ids).min()>=3
 write_stem(folder,'.poly',frame.vertex_x,frame.vertex_y,ids,0)
 return pd.Index(cell)
def tx_input(folder,path,cell,ref):
 ct=np.zeros((G,2),np.int64)
 codes=[]
 cols=['feature_name','cell_id','qv','x_location','y_location','overlaps_nucleus']
 for b in pq.ParquetFile(path).iter_batches(600000,columns=cols):
  t=b.to_pandas()
  gi=genes.get_indexer(decode(t.feature_name.to_numpy()))
  use=(gi>=0)&(t.qv.to_numpy()>=20)
  j=gi[use];c=decode(t.cell_id.to_numpy()[use]);valid=c!='UNASSIGNED'
  ct[:,0]+=np.bincount(j,minlength=G)
  ct[:,1]+=np.bincount(j[~valid],minlength=G)
  i=cell.get_indexer(c[valid]);j=j[valid]
  if (i<0).any():raise ValueError('Assigned IDs missing from polygons, inspect before analysis')
  nc=t.overlaps_nucleus.to_numpy()[use][valid]
  assert np.isin(nc,[0,1]).all()
  codes.append(((i*G+j)*2+nc.astype(int)).astype('int32'))
  write_stem(folder,'.tx',t.x_location.to_numpy()[use][valid],t.y_location.to_numpy()[use][valid],i,j)
 if ref is not None:assert np.array_equal(ct,ref[['qv20_total_n','qv20_outside_n']].to_numpy()),'Mismatch with old 480-gene counts'
 key,num=np.unique(np.concatenate(codes),return_counts=True)
 del codes
 u,ix=np.unique(key//2,return_inverse=True)
 i=u//G;j=u%G
 x=np.bincount(ix,weights=num*(key%2==0));y=np.bincount(ix,weights=num*(key%2==1))
 assert np.array_equal(np.bincount(j,weights=x+y,minlength=G),ct[:,0]-ct[:,1])
 hit=np.bincount(i[np.isin(j,genes.get_indexer(markers))],minlength=len(cell))
 return i,j,x,y,hit
def call_hivis(d):
 if min(d.nonN.sum(),d.nuc.sum())==0:raise ValueError('Empty compartment')
 a=run(d.nonN.to_numpy(int),d.nuc.to_numpy(int),d.gene.to_list())
 assert (a.gene.to_numpy()==d.gene.to_numpy()).all()
 a['FC']=2**a.log2fc
 a['display_rank']=a.FC.where(a.count1+a.count2>=100).rank(ascending=False,method='min')
 a['eligible']=int((a.count1+a.count2>=100).sum())
 return a
def hi(i,j,x,y,hit):
 A=np.bincount(i,weights=x)[i];B=np.bincount(i,weights=y)[i];T=A+B;M=x+y
 pieces=[]
 for k in [0,1,2]:
  w=hit[i]>=k;v=w&(T>M)&(A>0)&(B>0)
  def bc(z,b=v):return np.bincount(j[b],weights=z[b],minlength=G)
  pieces.append(pd.DataFrame(dict(scope=k,gene=genes,nonN=bc(x,w),nuc=bc(y,w),cells=bc(np.ones(len(x))),spots=bc(M),obs=bc(x),expected=bc(M*A/T),num=bc(x*(B-y)/T),den=bc(y*(A-x)/T))))
 return pd.concat(pieces)
def spatial(pkg,hit,mode):
 names=[pkg+'/'+str(h) for h in range(N)]
 subprocess.run(['./sprawl','6',str(mode)],input='\n'.join(names)+'\n',text=True,check=True)
 tot=np.zeros((3,4,5,G));qc=[]
 for name in names:
  f=Path('stats')/name
  v=np.fromfile(f.with_suffix('.bin'),dtype='i,i,i,i,f,f,f,f,f,f,f')
  i,j,m,n,p,c,var,ra,pu,rm,pm=[v['f'+str(k)] for k in range(11)]
  q=list(map(int,f.with_suffix('.qc').read_text().strip().split(',')[1:]))
  assert sum(m[j==genes.get_loc('GPX3')])==q[7] and m.sum()==q[5] and len(v)==q[-1]
  qc.append(q)
  for k in [0,1,2]:
   for a,(score,mid) in enumerate([(p,p),(c,c),(ra,rm),(pu,pm)]):
    keep=(hit[i]>=k)&np.isfinite(score)
    def bc(z):return np.bincount(j[keep],weights=z[keep],minlength=G)
    counts=np.bincount(j[keep],minlength=G)
    tot[k,a]+=np.stack([counts,bc(m),bc(score),bc(var) if a<2 else counts*1002/3000,bc(mid)])
  f.with_suffix('.bin').unlink()
 ds=[]
 for k in [0,1,2]:
  for a,name in enumerate(['Peripheral','Central','Radial','Punctate']):
   nc,nt,s,v,md=tot[k,a]
   ds.append(pd.DataFrame(dict(scope=k,metric=name,gene=genes,cells=nc,spots=nt,score_sum=s,variance=v,mid_sum=md,mode=mode)))
 q=pd.DataFrame([np.sum(qc,axis=0)],columns='total controls edge low unmatched kept inside GPX3_kept GPX3_inside cells paircells records'.split())
 return pd.concat(ds),q.assign(mode=mode)
def stats(d):
 d=d.copy()
 d['score']=d.score_sum/d.cells;d['midtie']=d.mid_sum/d.cells;d['z']=d.score_sum/np.sqrt(d.variance)
 p=(np.log(2)+log_ndtr(-abs(d.z)))/np.log(10)
 d['neglog10p']=-p
 order=p.dropna().sort_values()
 logq=order+np.log10(len(order)/np.arange(1,len(order)+1))
 d['neglog10q']=-logq[::-1].cummin()[::-1].clip(upper=0)
 d['BH_q']=10.**(-d.neglog10q.where(d.neglog10q<307))
 d['rank']=d.score.where(d.cells>=100).rank(ascending=False,method='min')
 d['eligible']=(d.cells>=100).sum()
 return d
def sumup(slides):
 hs=[];ss=[];qs=[]
 for slide in slides:
  for name,ds in [('hi',hs),('sp',ss),('qc',qs)]:
   ds.append(pd.read_csv(out/(slide+'_'+name+'.csv')).assign(unit=slide))
 h=pd.concat(hs,ignore_index=True);s=pd.concat(ss,ignore_index=True)
 pd.concat(qs).to_csv(out/'qc.csv',index=False)
 if len(slides)==9:
  for data,keys in [(h,['scope','gene']),(s,['scope','mode','metric','gene'])]:
   for lab,mask in [('all9',data.unit.isin(slides)),('linked8',data.unit.isin(slides)&(data.unit!='0011186'))]:
    sums=data[mask].groupby(keys,as_index=False).sum(numeric_only=True).assign(unit=lab)
    if 'mode' in keys:s=pd.concat([s,sums],ignore_index=True)
    else:h=pd.concat([h,sums],ignore_index=True)
 h['excess_pp']=100*(h.obs-h.expected)/h.spots
 h['MH_OR']=h.num/h.den.where(h.den>0)
 hh=[]
 for (lab,k),g in h.groupby(['unit','scope']):
  a=call_hivis(g)
  hh.append(g.merge(a,on='gene',validate='1:1'))
 h=pd.concat(hh,ignore_index=True)
 s=pd.concat([stats(v) for _,v in s.groupby(['unit','scope','mode','metric'])],ignore_index=True)
 for df,title in [(h,'HiVis'),(s,'SPRAWL')]:
  df.to_csv(out/(title+'.csv'),index=False)
  df[df.gene=='GPX3'].to_csv(out/('GPX3_'+title+'.csv'),index=False)
 if len(slides)==9:
  checks=[]
  for df,keys,metric in [(s,['scope','mode','metric','gene'],'score'),(h,['scope','gene'],'log2fc'),(h,['scope','gene'],'excess_pp')]:
   for cohort,ids in [('all9',slides),('linked8',[u for u in slides if u!='0011186'])]:
    a=df[df.unit.isin(ids)].copy();a['run']=a.unit.map(meta.experiment_uuid)
    x=a.pivot(index=keys,columns='unit',values=metric)
    y=a.groupby(keys+['run'])[metric].mean().unstack()
    t=pd.DataFrame(dict(mean=x.mean(axis=1),min=x.min(axis=1),max=x.max(axis=1),positive=(x>0).sum(axis=1),tested=x.count(axis=1),run_positive=(y>0).sum(axis=1),nrun=y.count(axis=1),run_mean=y.mean(axis=1))).reset_index()
    t['run_p']=[binomtest(int(k),5).pvalue if n==5 else np.nan for k,n in zip(t.run_positive,t.nrun)]
    t['run_q']=t.groupby(keys[:-1]).run_p.transform(lambda v:pd.Series(multipletests(v.dropna(),method='fdr_bh')[1],index=v.dropna().index) if v.notna().any() else np.nan)
    checks.append(t.assign(cohort=cohort,endpoint=metric))
  pd.concat(checks).to_csv(out/'stability.csv',index=False)
def analyze(slide,bnd,tx):
 pkg='X'+str(list(meta.index).index(slide))
 folder=Path('cache')/pkg
 for dd in [folder,Path('stats')/pkg]:
  dd.mkdir(exist_ok=True,parents=True)
  for h in range(N):
   for suf in ['.tx','.poly','.bin','.qc']:(dd/(str(h)+suf)).unlink(missing_ok=True)
 (folder/'genes.txt').write_text('\n'.join(genes)+'\n')
 ref=labels[labels.slide==slide].set_index('name').loc[genes]
 p=table(bnd);cell=poly_input(folder,p);p.unlink()
 assert len(cell)==int(meta.loc[slide,'num_cells'])
 p=table(tx);i,j,x,y,hit=tx_input(folder,p,cell,ref);p.unlink()
 h=hi(i,j,x,y,hit);del i,j,x,y
 h.to_csv(out/(slide+'_hi.csv'),index=False)
 ss=[];qq=[]
 for mode in [0,3]:
  s,q=spatial(pkg,hit,mode);ss.append(s);qq.append(q)
  assert int(q.total.iloc[0])==int((ref.qv20_total_n-ref.qv20_outside_n).sum())
  assert q.unmatched.iloc[0]==0
 pd.concat(ss).to_csv(out/(slide+'_sp.csv'),index=False)
 pd.concat(qq).to_csv(out/(slide+'_qc.csv'),index=False)
 for f in list(folder.glob('*.tx'))+list(folder.glob('*.poly')):f.unlink()
 (out/(slide+'.done')).write_text('validated\n')
def main():
 completed=[]
 for slide in meta.index:
  if not (out/(slide+'.done')).exists():
   pair=[next(a for a in files if a['filename'].endswith('_'+slide+'_'+s+'.parquet.gz')) for s in ['cell_boundaries','transcripts']]
   if not all(ok(D/a['filename'],a) for a in pair):
    print('Pending',slide);continue
   print('Analyzing',slide,flush=True);analyze(slide,*(D/a['filename'] for a in pair))
  completed.append(slide)
 if completed:sumup(completed)
 print('Complete',len(completed),'of 9 slides')
 if len(completed)!=9:sys.exit(2)
if __name__=='__main__':main()
