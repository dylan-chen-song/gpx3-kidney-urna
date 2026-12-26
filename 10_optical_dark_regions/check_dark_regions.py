"""New audit of the preserved optical-region count tables. No calls to the segmenter."""
from pathlib import Path
from csv import DictReader
import sys
root=Path(sys.argv[1])  # path to GPX3_v11_2
def rows(f):
    with (root/'anatomy'/f).open(encoding='utf-8-sig') as f:
        return list(DictReader(f))
def total(t,k):
    return sum(int(r[k]) for r in t)
m=[r for r in rows('F010/GPX3_F010_18_regions.csv') if r['zone_um']=='inside']
assert len(m)==18 and (total(m,'GPX3'),total(m,'all_RNA'))==(1,844)
print('F010, 18 inside contours',total(m,'GPX3'),total(m,'all_RNA'))
a=rows('dark52/GPX3_dark52.csv')
assert len(a)==len({r['FOV'] for r in a})==52 and len({r['sample'] for r in a})==14
assert {r['id'] for r in a}=={f'T{i:02d}' for i in range(1,53)}
assert [total(a,key) for key in ['core_gp','core_all','ring_gp','ring_all','inner_edge_gp','inner_edge_all']]==[21,1528,1215,176017,49,4328]
for name,t in [('all 52',a),('without T39',[r for r in a if r['id']!='T39'])]:
    for zone in ['dark','inner_edge','core','ring']:
        g,n=[total(t,zone+'_'+k) for k in ('gp','all')]
        area=sum(float(r[zone+'_area']) for r in t)
        print(name,zone,'GPX3',g,'all',n,'GPX3 percent',100*g/n,'GPX3 per 100 um2',100*g/area)
for k in ('dark_change','ring_change'):
    s=rows('mesmer_2/areas.csv')
    assert len(s)==20 and sum(float(r[k])<0 for r in s)==18
    print(k,'18/20 lower coverage')
