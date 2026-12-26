import numpy as np,pandas as pd,scipy.sparse as sp,anndata as ad,ast,types,os,hashlib,warnings
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
from tqdm import tqdm
from pathlib import Path
from types import SimpleNamespace
def load(file,names,cls=None):
 path=Path('wheel/HiVis')/file
 body=ast.parse(path.read_text()).body
 if cls:body=next(x.body for x in body if isinstance(x,ast.ClassDef) and x.name==cls)
 defs=[x for x in body if isinstance(x,ast.FunctionDef) and x.name in names]
 assert len(defs)==len(names)
 env=globals().copy()
 exec(compile(ast.Module(body=defs,type_ignores=[]),str(path),'exec'),env)
 return SimpleNamespace(**{n:env[n] for n in names})
HiVis_utils=load('HiVis_utils.py',['dge','p_adjust','matnorm','_gene_totals'])
AnalysisVisium=load('HiVis_analysis.py',['dge'],'AnalysisVisium')
def run(a,b,genes):
 x=np.stack([a,b]).astype('int64')
 assert min(x.sum(axis=1))>0
 d=ad.AnnData(X=x.copy(),obs=pd.DataFrame({'comp':['side1','side2']},index=['a','b']),var=pd.DataFrame(index=genes))
 instance=SimpleNamespace(main=SimpleNamespace(adata=d))
 df=AnalysisVisium.dge(instance,'comp','side1','side2',method='fisher_exact',two_sided=True)
 df=df[['gene','side1','side2','log2fc','pval','qval']].copy()
 df['count1']=a;df['count2']=b;df['total1']=sum(a);df['total2']=sum(b)
 assert np.allclose(df.side1,a/sum(a)) and np.allclose(df.side2,b/sum(b))
 df.loc[(a+b)==0,'log2fc']=np.nan
 return df.reset_index(drop=True)
if __name__=='__main__':print(run(np.array([10,100,0]),np.array([5,200,0]),['A','B','C']))
