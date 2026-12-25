"""GPX3 50 µm PT pairs. Python 3.12. No rounded values are used.
python GPX3_ratios.py --rings   # run original code/stats.py on inputs/rings.parquet
python GPX3_ratios.py           # recompute from counts in GPX3_patients_30.csv, stdlib only
"""
from pathlib import Path
import argparse, csv, runpy
from statistics import median
from math import isfinite, isclose

ROOT = Path(__file__).resolve().parent
PAT = ROOT / 'GPX3_patients_30.csv'
KEY = ['study','patient_id','pkg','sample']
COUNTS = ['n','total','inside','extra','celllike','unscored','bio','unmatched_extra','expected']

def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    with path.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def from_rings():
    # all_groups[0] holds the original unrounded, primary 0–50 µm arm totals.
    env=runpy.run_path(str(ROOT/'code/stats.py'))
    g=env['all_groups'][0]
    assert len(g)==60 and g.method.eq('primary').all()
    idx=['study','pkg','sample']
    patients=read(ROOT/'inputs/patient_ids.csv')
    for r in patients:
        for arm,tag in [('low','ref'),('high','inj')]:
            t=g[g.arm.eq(arm)].set_index(idx).loc[tuple(r[k] for k in idx)]
            for k in COUNTS:
                v=float(t[k])
                assert k=='expected' or v.is_integer()
                r[tag+'_'+k]=v if k=='expected' else int(v)
            for k,v in measures(r,tag).items():
                if k in t.index:
                    assert isclose(v,t[k],rel_tol=1e-14,abs_tol=1e-14)
    return patients

def measures(r,tag):
    a={k:float(r[tag+'_'+k]) for k in COUNTS}
    N=a['total']                       # all GPX3 centre–point pairs
    O=a['extra']-a['unmatched_extra']   # matched extracellular pairs
    E=a['expected']                    # sum of local probabilities
    assert N==sum(a[k] for k in ['inside','extra','celllike','unscored'])
    assert 0<E<N<=a['bio'] and a['unmatched_extra']==0 and a['n']>0
    return dict(excess_pp=100*(O-E)/N, OE=O/E, extra_pct=100*a['extra']/N,
                expected_pct=100*E/N, extra_to_inside=a['extra']/a['inside'],
                total_CPM=1e6*N/a['bio'], inside_CPM=1e6*a['inside']/a['bio'],
                extra_CPM=1e6*a['extra']/a['bio'], total_per_center=N/a['n'],
                extra_per_center=a['extra']/a['n'])

def calculate(patients):
    assert len(patients)==len({(r['study'],r['sample']) for r in patients})==30
    assert len({r['patient_id'] for r in patients})==30
    rows=[]
    for r in sorted(patients,key=lambda r:r['patient_id']):
        out={k:r[k] for k in KEY}
        lo,hi=measures(r,'ref'),measures(r,'inj')
        for m,a in lo.items():
            b=hi[m]
            assert a>0 and isfinite(b)
            out['ref_'+m],out['inj_'+m]=a,b
            out['ratio_'+m]=b/a
            out['delta_'+m]=b-a
        for tag in ['ref','inj']:
            for k in COUNTS:
                out[tag+'_'+k]=r[tag+'_'+k]
        rows.append(out)
    summary=[]
    for study,n in [('Calgary',17),('Edinburgh',13)]:
        s=[r for r in rows if r['study']==study]
        assert len(s)==n
        for m in lo:
            ref,inj,ratio,delta=([r[p+'_'+m] for r in s] for p in ['ref','inj','ratio','delta'])
            summary.append(dict(study=study,metric=m,n=n,median_ref=median(ref),
                median_inj=median(inj),median_paired_ratio=median(ratio),
                median_paired_pct_change=median([100*(x-1) for x in ratio]),
                median_paired_delta=median(delta),down=sum(d<0 for d in delta),
                up=sum(d>0 for d in delta),equal=sum(d==0 for d in delta),
                ratio_of_group_medians_for_audit=median(inj)/median(ref)))
    return rows,summary

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rings',action='store_true')
    arg=parser.parse_args()
    rows,summary=calculate(from_rings() if arg.rings else read(PAT))
    if arg.rings:
        write(PAT,rows)
    else:
        original=read(PAT)
        for x,y in zip(rows,original):
            assert all(str(v)==y[k] for k,v in x.items() if not isinstance(v,float))
            assert all(v==float(y[k]) for k,v in x.items() if isinstance(v,float))
    write(ROOT/'GPX3_cohorts.csv',summary)
    for x in summary:
        print(x['study'],x['metric'],x['median_paired_ratio'],x['down'],x['n'])
