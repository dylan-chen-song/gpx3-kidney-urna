import csv,hashlib,sys
from pathlib import Path
mode=sys.argv[1] if len(sys.argv)>1 else 'main'
assert mode in ('main','all')
n=0
for row in csv.DictReader(open('manifest.csv')):
 if mode=='main' and row['archive']!='GPX3_R345_TroutPy_v2.zip':continue
 p=Path(row['path'])
 assert p.stat().st_size==int(row['bytes']),str(p)
 with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==row['sha256'],str(p)
 n+=1
print('SHA-256 PASS',n)
