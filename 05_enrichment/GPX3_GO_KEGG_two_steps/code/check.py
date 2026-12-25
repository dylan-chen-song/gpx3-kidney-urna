from pathlib import Path
import csv, numpy as np
from scipy.stats import hypergeom
root=Path(__file__).resolve().parents[1]; res=root/'results'
def rows(path):
 with open(path,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
out=[]
for m in rows(res/'summary.csv'):
 step,k=m['step'],m['category']
 tag=step+'_'+k
 terms=rows(res/(tag+'_all.csv'))
 assert len(terms)==int(m['tested'])==len({r['ID'] for r in terms})
 hit={r['ID'] for r in rows(res/(tag+'_default.csv'))}
 assert hit=={r['ID'] for r in terms if r['passed_default']=='TRUE'}
 assert len(hit)==int(m['passed_default'])
 genes={r['gene'] for r in rows(res/('step1_203.csv' if step=='step1' else 'step2_92.csv'))}
 a,n=np.array([list(map(int,r['GeneRatio'].split('/'))) for r in terms]).T
 b,N=np.array([list(map(int,r['BgRatio'].split('/'))) for r in terms]).T
 assert all(x==len(set(r['gene_symbols'].split('/')))==int(r['Count']) and set(r['gene_symbols'].split('/'))<=genes for r,x in zip(terms,a))
 assert all(n==int(m['mapped_genes'])) and all(N==int(m['mapped_background'])) and min(b)>=10 and max(b)<=500
 p=hypergeom.sf(a-1,N,b,n)
 order=np.argsort(p); q=np.empty_like(p)
 q[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(max=1)
 errors=[]
 for values,key in [(p,'pvalue'),(q,'p.adjust'),((a/n)/(b/N),'FoldEnrichment')]:
  saved=np.array([float(r[key]) for r in terms])
  np.testing.assert_allclose(values,saved,atol=1e-30,rtol=1e-10)
  errors.append(max(abs(values-saved)))
 out.append([tag,len(p),len(hit)]+errors)
with open(res/'verification.csv','w') as f:
 w=csv.writer(f);w.writerow(['analysis','tested','passed_default','max_abs_error_p','max_abs_error_BH','max_abs_error_fold']);w.writerows(out)
print(out)
