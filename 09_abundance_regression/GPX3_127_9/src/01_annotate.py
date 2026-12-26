import pandas as pd,numpy as np,gzip,re,hashlib
from pathlib import Path as P
from collections import defaultdict
assert hashlib.sha256(P('results/00_frozen.csv').read_bytes()).hexdigest()==P('results/00_frozen.sha256').read_text().split()[0]
d=pd.read_csv('results/00_frozen.csv')
h=pd.read_table('inputs/hgnc.tsv',low_memory=False,dtype=str,keep_default_na=False).query("status=='Approved'").set_index('symbol')
u=pd.read_table('inputs/uniprot.tsv',keep_default_na=False,dtype=str,quoting=3).set_index('Entry')
u.columns=['primary','syn','signal','tm','location']
alias=defaultdict(set)
for sym,v in h.prev_symbol.items():
 for k in v.split('|'):
  if k:alias[k].add(sym)
def resolve(g):
 if g in h.index:return g
 if len(alias[g])==1:return next(iter(alias[g]))
 return ''
want=set(d.gene);syms={resolve(g) for g in want}-{''}
features=defaultdict(lambda:defaultdict(list));info={}
with gzip.open('inputs/mane.gz','rt') as fh:
 for line in fh:
  if line.startswith('#'):continue
  ar=line.rstrip().split('\t')
  if len(ar)<9 or ar[2] not in ('mRNA','exon','CDS') or 'tag=MANE Select' not in ar[-1]:continue
  att=dict(y.split('=',1) for y in ar[-1].split(';') if '=' in y);g=resolve(att.get('gene',''))
  if g not in syms:continue
  tid=att.get('transcript_id') or att.get('Parent','').removeprefix('rna-')
  if not tid:continue
  if ar[2]=='mRNA':info[tid]=(g,ar[6])
  else:features[tid][ar[2]].append((int(ar[3])-1,int(ar[4])))
def lens(exons,start,end,strand):
 return sum(b-a for a,b in exons),sum(max(0,b-max(a,end)) if strand=='+' else max(0,min(start,b)-a) for a,b in exons)
tx={}
for tid,(g,strand) in info.items():
 ex=features[tid]['exon'];cd=features[tid]['CDS']
 if not (ex and cd):continue
 L,R=lens(ex,min(a for a,b in cd),max(b for a,b in cd),strand)
 assert L>R>=0 and g not in tx,(g,tid,L,R)
 tx[g]=['MANE Select 1.4',tid,L,R,strand]
with gzip.open('inputs/refseq.gz','rt') as fh:
 for line in fh:
  r=line.split('\t');g=resolve(r[12])
  if g not in syms or g in tx or '_' in r[2] or not r[1].startswith('NM_'):continue
  ex=list(zip(map(int,r[9].strip(',').split(',')),map(int,r[10].strip(',').split(','))))
  L,R=lens(ex,int(r[6]),int(r[7]),r[3]);tx[g]=['RefSeq Select',r[1],L,R,r[3]]
records=[]
family=h[h.gene_group.str.split('|').map(lambda l:'Selenoproteins' in l)]
assert len(family)==25
family[['hgnc_id','ensembl_gene_id','uniprot_ids']].to_csv('inputs/selenoproteins.csv')
for k in sorted(want):
 g=resolve(k);ids=sorted(set(h.loc[g,'uniprot_ids'].split('|'))&set(u.index)) if g else []
 if not ids and g:ids=u.index[u.primary.isin([g,k])].tolist()
 t=tx.get(g,['','',np.nan,np.nan,'']);sig=tm=sec=strict=np.nan
 if ids:
  v=u.loc[ids];flags=v.signal.str.contains('SIGNAL ');trans=v.tm.str.contains('TRANSMEM ');secret=v.location.str.contains(r'\bSecreted\b')
  def consistent(s):return int(s.iloc[0]) if s.nunique()==1 else np.nan
  sig,tm,sec,strict=map(consistent,[flags,trans,secret,flags&~trans&secret])
 status='complete' if np.isfinite(sig) and t[0] else 'unresolved/composite' if not g else 'noncoding/no reviewed protein' if not ids else 'ambiguous signal' if not np.isfinite(sig) else 'missing transcript'
 records.append([k,g,h.loc[g,'hgnc_id'] if g else '',h.loc[g,'ensembl_gene_id'] if g else '','|'.join(ids),sig,tm,sec,strict,int(g in family.index) if g else np.nan,*t,status])
an=pd.DataFrame(records,columns=['gene','symbol','HGNC','ensembl','uniprot','signal','TM','secreted','strict','selenium','source','transcript','length','utr3','strand','status'])
an.to_csv('results/01_annotation.csv',index=False)
a=d.merge(an,on='gene',validate='many_to_one');a.to_csv('results/01_panel.csv',index=False);print(pd.crosstab(a.study,a.status).to_string());print(an.loc[an.selenium==1].to_string(index=False));print(an.groupby('source').size());print(an[an.status=='missing transcript'].gene.tolist())
