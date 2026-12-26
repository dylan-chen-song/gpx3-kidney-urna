import csv,hashlib,subprocess,sys,shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
D=Path('raw')
D.mkdir(exist_ok=True)
def ok(p,row):
 if not p.is_file() or p.stat().st_size!=int(row['bytes']):return False
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()==row['sha256']
def fetch(row):
 n=row['filename']
 dest=D/n
 for p in [dest,Path.home()/'Downloads'/n]:
  if ok(p,row):
   if p!=dest:shutil.copy2(p,dest)
   print('verified',n,flush=True)
   return True
 tmp=D/(n+'.part')
 if ok(tmp,row):
  tmp.replace(dest)
  return True
 if tmp.exists() and tmp.stat().st_size>=int(row['bytes']):tmp.rename(D/(n+'.invalid'))
 assert row['url'].startswith('https://ftp.ncbi.nlm.nih.gov/geo/samples/') and row['url'].endswith('/'+n)
 import time
 for attempt in range(15):
  if ok(dest,row):return True
  pos=tmp.stat().st_size if tmp.exists() else 0
  print('downloading',n,'%.1f MB remaining'%((int(row['bytes'])-pos)/1e6),flush=True)
  status=subprocess.run(['curl','--fail','--location','--show-error','--silent','--proto','=https','--connect-timeout','20','--speed-limit','4096','--speed-time','45','--continue-at','-','--output',str(tmp),row['url']])
  if ok(tmp,row):
   tmp.replace(dest)
   print('verified',n,flush=True)
   return True
  if tmp.exists() and tmp.stat().st_size>=int(row['bytes']):break
  time.sleep(min(15,2+attempt))
 print('retry needed',n,flush=True)
 return False
if __name__=='__main__':
 rows=[r for r in csv.DictReader(open('ref/xenium_download_sha256.csv')) if r['filename'].endswith(('_transcripts.parquet.gz','_cell_boundaries.parquet.gz'))]
 assert len(rows)==18
 rows.sort(key=lambda r:(r['filename'][0:10]!='GSM8933093',r['filename']))
 if '--offline' in sys.argv:
  print(sum(ok(D/r['filename'],r) for r in rows),'of',len(rows),'verified');sys.exit()
 with ThreadPoolExecutor(3) as pool:results=list(pool.map(fetch,rows))
 if not all(results):sys.exit(1)
