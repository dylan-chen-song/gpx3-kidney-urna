"""Locate frozen inputs without modifying any original."""
from base import *
pr=P(os.getenv('GPX3_ROOT','data'))/'Project'
meta={P(f).name:h for h,f in (v.split() for v in P('kit/ref/metadata.sha256').read_text().splitlines() if v)}
sources={r.filename:r.sha256 for r in files.itertuples()};sources.update(meta)
if 'RAW' not in os.environ:raise SystemExit('Set RAW to the flat input directory')
raw.mkdir(exist_ok=True,parents=True)
for name,h in sources.items():
 dst=raw/name
 if not dst.exists():
  options=[pr/'Hamburg'/'raw'/name,*list((pr/'gpx3_spatial_data').glob('*/'+name))]
  hits=[p for p in options if p.is_file()]
  if len(hits)!=1:raise SystemExit('Cannot identify '+name)
  dst.symlink_to(hits[0].resolve())
 if name in meta:
  assert digest(dst)==h,name
  print(name,'OK')
