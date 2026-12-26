import zipfile,hashlib,os
from pathlib import Path
base=Path('.')
patterns=['README.md','GPX3_GSE294965.md','GPX3_GSE294965.png','summary/*','ref/*','ref/author/*','decomp/*.csv','localization/0*','localization/qc.csv','results/GPX3_slides.csv','results/genes.csv','results/patient_radius.csv','wheel/**/*','engine.py','get_data.py','aggregate.py','process.py','conditional.cpp','conditional.py','author.py','check.py','sprawl.cpp','figure.R','report.py','test_pipeline.py','validate_conditional.py','reproduce.sh','package.py']
names=sorted(set(t for pat in patterns for t in base.glob(pat) if t.is_file() and t.suffix!='.pyc' and not t.name.startswith('.')))
with zipfile.ZipFile('GPX3_GSE294965_full.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
 for f in names:z.write(f,'GPX3_GSE294965/'+str(f))
 z.writestr('GPX3_GSE294965/FINGERPRINTS.txt',''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+str(f)+'\n' for f in names))
with zipfile.ZipFile('GPX3_GSE294965_full.zip') as z:assert z.testzip()==None
print(len(names),'files validated')
