"""New wrapper. Use archived five-figure sources with six-figure output filenames."""
from pathlib import Path
import sys, tempfile, shutil, subprocess
here=Path(__file__).resolve().parent
source=Path(sys.argv[1]).resolve() # project outputs folder
dest=Path(sys.argv[2]).resolve()
dest.mkdir(parents=True,exist_ok=True)
for old,key,subject in [(3,'3_ABCD','enrichment'),(4,'4_Waterfall','injury'),(5,'5_uEV','urine_EV')]:
    num=old+1
    package=here/f'Figure_{num}_{subject}'
    with tempfile.TemporaryDirectory() as work:
        stage=Path(work)
        for name in (f'figure{old}.py','palette.py'):
            shutil.copy2(package/name,stage/name)
        assets=source/('GPX3_Paul_Tol_Fig'+key)/'inputs'
        if old==3:
            for sub in ('GPX3_127_9','GPX3_GO_KEGG_two_steps'):
                shutil.copytree(assets/sub,stage/'inputs'/sub)
        else:
            shutil.copytree(assets,stage/'inputs')
        subprocess.run([sys.executable,'-B',f'figure{old}.py'],cwd=stage,check=True)
        for ext in ['pdf','png','svg']:
            f=stage/'figures'/f'Figure_{old}.{ext}'
            if f.exists():shutil.copy2(f,dest/f'Figure_{num}.{ext}')
