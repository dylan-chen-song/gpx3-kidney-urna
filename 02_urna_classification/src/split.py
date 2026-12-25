import csv,os,subprocess,concurrent.futures as cf
from pathlib import Path as P
def load(name):return list(csv.DictReader(open('kit/ref/'+name+'.csv',encoding='utf-8-sig')))
import yaml
target=yaml.safe_load(P('config.yaml').read_text())['target']
R=P(os.getenv('RAW','../raw'))
def run(r):
 p=r['pkg'];d=P('intermediate')/p;d.mkdir(exist_ok=True)
 t=[z for z in load('raw_target_counts_all9') if z['pkg']==r['name']]
 names=sorted(t,key=lambda z:(0 if z['target']==target else 1 if z['control_class']=='biological_or_other' else 2 if z['control_class']=='negative_probe' else 3,z['target']))
 (d/'names').write_text(''.join(z['target']+'\n' for z in names))
 if not (d/'totals').exists():subprocess.run(['./parse',R/r['filename'],d],check=True)
 a=[int(x) for x in (d/'totals').read_text().splitlines()]
 assert len(a)==len(names)
 with open('qc/'+p+'_raw.csv','w') as f:
  f.write('target,control_class,historical,raw,corrected\n')
  for i,z in enumerate(names):f.write(f"{z['target']},{z['control_class']},{z['total_n']},{a[i]*(2 if p=='W1' else 1)},{a[i]}\n")
 print(p,'raw mismatches',sum(v*(2 if p=='W1' else 1)!=int(z['total_n']) for v,z in zip(a,names)),flush=True)
with cf.ThreadPoolExecutor(5) as pool:list(pool.map(run,reversed([r for r in load('files') if '_tx_file' in r['filename']])))
