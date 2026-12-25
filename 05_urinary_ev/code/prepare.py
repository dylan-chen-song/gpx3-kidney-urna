from pathlib import Path
import gzip,csv,hashlib,io,collections,re
import pandas as pd,numpy as np
from scipy.stats import false_discovery_control
P=Path(__file__).resolve().parents[1];I=P/'inputs';W=P/'intermediate';R=P/'results'
for d in (W,R,P/'figures'):d.mkdir(exist_ok=True)
h=pd.read_csv(I/'HGNC.tsv.gz',sep='\t',dtype=str,keep_default_na=False)
cc=h.query("locus_group=='protein-coding gene' and status=='Approved'");coding=set(cc.symbol)
def lookup(a,b):
 d=collections.defaultdict(set)
 for x,y in zip(a,b):
  if x and y:d[x].add(y)
 return {x:next(iter(v)) for x,v in d.items() if len(v)==1}
prev=h.assign(old=h.prev_symbol.str.split('|')).explode('old');old=lookup(prev.old,prev.symbol);current=set(h.symbol)
def norm(x):return x if x in current else old.get(x,x)
en=lookup(h.ensembl_gene_id,h.symbol);ent=lookup(h.entrez_id,h.symbol)
def dump(n,z,meta):
 assert z.index.is_unique and z.columns.is_unique and z.notna().all().all() and list(meta.index)==list(z.columns)
 assert not (z<0).any().any() or n=='Zhao'
 z.to_csv(W/(n+'.tsv.gz'),sep='\t',index_label='gene');meta.to_csv(W/(n+'_meta.csv'),index_label='id')
 print(n,z.shape,meta.group.value_counts().to_dict(),flush=True)
def maprows(df,mp):
 df.index=df.index.str.strip().str.split('.').str[0].map(mp);df=df[df.index.isin(coding)]
 return df.groupby(level=0).sum()
# Published model coefficients; don't infer private phenotypes from S9 ordering.
s=pd.read_excel(I/'mmc5.xlsx',header=2).iloc[:,1:];s.columns=['source_gene','log2FC','p','reported_Bonferroni']
s['gene']=s.source_gene.map(norm);dup=s.gene.duplicated(False)
s.loc[dup,'gene']=s.loc[dup,'source_gene'];assert s.gene.is_unique
s['BH']=false_discovery_control(s.p);s['Bonferroni']=np.minimum(s.p*len(s),1.)
assert np.allclose(s.Bonferroni,s.reported_Bonferroni,atol=1e-10) and len(s)==10596
s['rank_by_p']=s.p.rank(method='min').astype(int);s.to_csv(R/'Dwivedi.csv',index=False)
m=pd.read_excel(I/'mmc3.xlsx',header=4,index_col=1).iloc[:,1:];assert set(m.index)==set(s.source_gene)
m.index=m.index.map(s.set_index('source_gene').gene);dump('Dwivedi',m,pd.DataFrame({'group':'unlabeled','collection':[c.split('_',1)[1] for c in m]},index=m.columns))
# Zhao: Agilent annotation. Reject conflicting/ambiguous transcript assignments.
a=pd.read_csv(I/'annotation.tsv.gz',sep='\t',dtype=str,keep_default_na=False).query("ControlType=='0'").copy()
ref=pd.read_csv(I/'ncbiRefSeq.txt.gz',sep='\t',header=None,usecols=[1,12],dtype=str,keep_default_na=False)
tx=pd.read_csv(I/'wgEncodeGencodeAttrsV47.txt.gz',sep='\t',header=None,usecols=[0,1,4],dtype=str,keep_default_na=False)
ra=h.assign(ref=h.refseq_accession.str.split('|')).explode('ref')
mp=lookup(list(ref[1].str.split('.').str[0])+list(ra.ref)+list(tx[4].str.split('.').str[0]),list(ref[12].map(norm))+list(ra.symbol)+[en.get(x.split('.')[0],norm(y)) for x,y in zip(tx[0],tx[1])])
def probe(row):
 vals={mp[x] for x in (row.GB_ACC.split('.')[0],row.SPOT_ID.split('.')[0]) if x in mp}
 return next(iter(vals)) if len(vals)==1 else ''
a['gene']=[probe(r) for r in a.itertuples()];a=a[a.gene.isin(coding)]
fn=I/'GSE218929_series_matrix.txt.gz';meta={}
with gzip.open(fn,'rt') as f:
 for r in csv.reader(f,delimiter='\t'):
  if not r:continue
  if r[0]=='!series_matrix_table_begin':break
  if r[0]=='!Sample_characteristics_ch1':meta[r[1].split(':')[0].lower()]=[v.split(': ')[-1] for v in r[1:]]
  if r[0]=='!Sample_title':meta['title']=r[1:]
  if r[0]=='!Sample_geo_accession':idx=r[1:]
z=pd.read_csv(fn,sep='\t',comment='!',index_col=0);assert z.index.is_unique and list(z)==idx
meta=pd.DataFrame(meta,index=idx);meta['group']=meta.title.str.replace(r' [0-9]+$','',regex=True).map({'type 2 diabetic nephropathy':'DN','type 2 diabetes mellitus':'DM'})
assert meta.group.value_counts().to_dict()=={'DN':12,'DM':12}
a=a[a.ID.isin(z.index)];a.to_csv(W/'Zhao_probe_map.csv.gz',index=False)
z=z.loc[a.ID];z.index=a.gene.values;dump('Zhao',z.groupby(level=0).median(),meta)
# Zhu: check all source counts before normalization.
idx=pd.read_csv(I/'NCBI_index.csv').set_index('run');u=pd.read_csv(I/'PRJNA1021489.info',sep='\t').set_index('run_accession').sort_index()
u['group']=u.sample_alias.str.replace(r'\d+$','',regex=True).map({'exUrineDN':'DN','exUrineD':'DM','exUrineNorm':'HC'});u['has_counts']=u.index.isin(idx.index)
assert u.group.notna().all() and u.sample_accession.is_unique;u.to_csv(R/'Zhu_availability.csv')
u=u[u.has_counts];arr={}
for r in u.index:
 b=gzip.decompress((I/'NCBI'/(r+'.tsv.gz')).read_bytes());assert hashlib.md5(b).hexdigest()==idx.loc[r,'md5'] and idx.loc[r,'biosample']==u.loc[r,'sample_accession']
 arr[r]=pd.read_csv(io.BytesIO(b),sep='\t',dtype={'Geneid':str},index_col=0).iloc[:,0]
m=pd.DataFrame(arr);assert m.notna().all().all();dump('Zhu',maprows(m,ent),u[['group','sample_alias']])
b=pd.read_excel(I/'JEV2-10-e12038-s003.xlsx',index_col=0).filter(regex='^UC_')
dump('UC',maprows(b,en),pd.DataFrame({'group':['HC' if int(x[3:])<=5 else 'Macro' for x in b]},index=b.columns))
st=pd.read_excel(I/'Storage1.xlsx',header=None).iloc[:,[1,2,3,4,5,7,14]];st.columns=['id','age','sex','disease','collection','temp','DNase']
st=st[st.id.astype(str).str.fullmatch('L[0-9]+') & st.DNase.eq('yes')].set_index('id')
assert len(st)==20 and st.temp.eq('-80°C').all() and st.collection.eq('24h').all()
st['group']=st.disease.str.split(', ').str[-1];m=pd.read_excel(I/'Storage10.xlsx',index_col=0)[st.index]
dump('Storage',maprows(m,en),st)
