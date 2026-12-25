"""Check frozen reference tables only. Optionally verify locally cached raw files."""
import argparse, csv, hashlib
from pathlib import Path
from collections import Counter, defaultdict
ROOT=Path(__file__).resolve().parent
def must(ok, msg):
    if not ok:
        raise ValueError(msg)
def read(name):
    with (ROOT/'ref'/name).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for buf in iter(lambda:f.read(2**20),b''):
            h.update(buf)
    return h.hexdigest()
def check():
    hashes=ROOT/'SHA256SUMS.txt'
    if hashes.exists():
        for line in hashes.read_text().splitlines():
            h,part=line.split('  ',1)
            must(digest(ROOT/part)==h,'Checksum mismatch: '+part)
    files=read('files.csv')
    units=read('unit_counts.csv')
    qc=read('QC.csv')
    off=read('frozen_offset_per_FOV_threshold_audit.csv')
    probes=read('negative_probes.csv')
    donors=read('Calgary_donors.csv')
    must(len(files)==len({x['filename'] for x in files})==36,'File manifest')
    must(set(Counter(x['pkg'] for x in files).values())=={2},'Expected two files per package')
    must(all(len(x['sha256'])==64 and int(x['bytes'])>0 for x in files),'File sizes and digests')
    must(len(units)==len(set(x['unit'] for x in units))==18,'18 input units')
    ck={x['unit']:x for x in units}
    must({x['name'] if not x['pkg'].startswith('H') else x['filename'].split('_')[1] for x in files}==set(ck),'Manifest and unit IDs')
    must(len(qc)==len({(x['pkg'],x['fov']) for x in qc})==594,'CosMx FOVs')
    must(Counter(x['pkg'][0] for x in qc)=={'C':249,'E':140,'W':205},'FOV counts by study')
    stem={x['pkg']:x['filename'].split('_tx_file')[0] for x in files if '_tx_file' in x['filename']}
    expected={(stem[x['pkg']],x['fov']) for x in qc if x['pkg'][0] in 'EW'}
    actual={(x['package_stem'],x['fov']) for x in off}
    must(actual==expected and len(off)==345,'Registration keys')
    must(len(donors)==17 and {x['donor'] for x in donors}=={x['sample'] for x in qc if x['pkg'].startswith('C')},'Calgary donor mapping')
    must(sum(int(x['GPX3_out']) for x in donors)==sum(int(x['GPX3_out']) for x in units if x['study']=='Calgary')==217696,'Calgary exterior count')
    must(len(probes)==len({(x['unit'],x['target']) for x in probes}),'Duplicate control name')
    expected={x['unit']:{'Calgary':19,'Edinburgh':19,'Washington':10,'Hamburg':20}[x['study']] for x in units}
    must(Counter(x['unit'] for x in probes)==expected,'Control panel sizes')
    g=read('gene_slides.csv')
    must(Counter(x['slide'] for x in g if x['feature_type']=='Gene Expression')=={u:480 for u in ck if ck[u]['study']=='Hamburg'},'Xenium panel')
    must(len({x['run'] for x in g})==5,'Xenium runs')
    for x in g:
        must(x['run']==ck[x['slide']]['run'],'Run ID')
        if x['name']=='GPX3':
            must(int(x['qv20_outside_n'])==int(ck[x['slide']]['GPX3_out']),'GPX3 QV20 count')
    base=read('R1_GPX3_local64.csv')
    must(len(base)==18 and {x['unit'] for x in base}==set(ck),'R1 matching units')
    for x in base:
        u=ck[x['unit']]
        k=int(u['multiplicity'])
        total=int(u['GPX3_n'])/k
        orig=int(u['GPX3_out'])/k
        valid=float(x['valid'])
        obs=float(x['observed'])
        exp=float(x['expected'])
        must(0 <= obs <= valid <= total and obs<=orig and 0<=exp<=valid,'R1 counts')
        must(abs(100*(obs-exp)/valid-float(x['local_pp']))<1e-8,'R1 delta')
        if x['unit']=='MTB1':
            must((k,total,orig,valid,obs)==(2,917910,259001,917909,259000),'MTB1 correction')
    must(sum(int(ck[x['unit']]['GPX3_n'])-float(x['valid']) for x in base if x['platform']=='Xenium')==1010,'Xenium R1 unmatched')
    print('PASS: R1 reference pp for 18 units and Washington count scales.')
    print('PASS: supplied reference files only. 18 units, 36 raw-file entries, 594 CosMx FOVs, 345 offsets, 17 Calgary sample labels, 9 Hamburg slides, 5 runs.')
    print('No RNA classification or noise estimation was run.')
    return files
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw',type=Path,help='Optional directory containing the 36 original files with original filenames')
    args=parser.parse_args()
    rows=check()
    if args.raw:
        issues=[]
        for row in rows:
            p=args.raw/row['filename']
            if not p.is_file(): issues.append(('MISSING',p))
            elif p.stat().st_size!=int(row['bytes']) or digest(p)!=row['sha256']: issues.append(('MISMATCH',p))
        for state,p in issues: print(state,p)
        if issues: raise SystemExit(1)
        print('PASS: 36 original files match the supplied manifest. No point-level count check was run.')
