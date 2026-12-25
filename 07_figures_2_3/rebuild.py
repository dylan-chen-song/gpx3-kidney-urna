"""Rebuild only the current manuscript Figures 1 and 2 from archived source assets."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2, copytree
from subprocess import run
import argparse, sys, hashlib
import pandas as pd
BASE=Path(__file__).resolve().parent
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('source', type=Path, help='GPX3 project root or flat input folder (README)')
cli.add_argument('--out',type=Path,default=BASE/'figures')
opt=cli.parse_args()
src=opt.source.resolve()
out=opt.out.resolve()
out.mkdir(parents=True,exist_ok=True)
def asset(file,sub):
    for p in (src/file,src/sub/file):
        if p.is_file():return p
    raise FileNotFoundError(file)
def invoke(folder,*args):
    run([sys.executable,'-B',*map(str,args)],cwd=folder,check=True)
with TemporaryDirectory(prefix='gpx3_fig12_') as tmp:
    tmp=Path(tmp)
    for name in ('english','layout','fig2_AE','fig2_P99'):
        copytree(BASE/name,tmp/name)
        for k in ('inputs','figures','preview'):
            (tmp/name/k).mkdir(exist_ok=True)
    en=tmp/'english'
    layout=tmp/'layout'
    ae=tmp/'fig2_AE'
    final=tmp/'fig2_P99'
    (en/'original').mkdir()
    copy2(asset('GPX3_Figures_1-2_v2_CN.pdf','outputs/GPX3_Figure_History/Original_Figures_1-2_CN/original'),en/'original')
    invoke(en,'extract.py')
    (en/'assets').rename(en/'source')
    for suffix in ['png','json']:
        copy2(asset('06_2A_036_ROI01_ABC_paper_light.'+suffix,'outputs/Calgary_8_ROI_ABC_paper_light_20261218'),en/'source')
    invoke(en,'build_en.py')
    for i in (1,2):
        copy2(en/f'figures/Figure_{i}_EN.pdf',layout/'inputs')
    roi=layout/'inputs/roi'
    roi.mkdir()
    if (src/'work/GPX3_Fig1_grid_export/exports').is_dir():
        invoke(layout,'prepare_rois.py',src/'work/GPX3_Fig1_grid_export/exports')
    else:
        for field in ['1A_066','4A_067']:
            for col in ['A','B']:
                copy2(asset(field+'_'+col+'.png','outputs/GPX3_Paul_Tol_Fig4_PT/inputs/roi'),roi)
    invoke(layout,'-c','import build as b; b.recolor(1); b.verify(1); b.recolor(2); b.verify(2)')
    copy2(layout/'figures/Figure_2.pdf',ae/'inputs/previous.pdf')
    invoke(ae,'assemble.py')
    copy2(ae/'figures/Figure_2.pdf',final/'inputs/Figure_2_AE.pdf')
    if (src/'GPX3_counts.csv').is_file() and (src/'negative_probe_totals.csv').is_file():
        for file in ('GPX3_counts.csv','negative_probe_totals.csv'):
            copy2(src/file,final/'inputs')
    else:
        t=pd.read_csv(asset('00_unit.csv.gz','outputs/GPX3_127_9/results'),dtype={'unit':str})
        g=t.loc[t.gene.eq('GPX3'),['study','pkg','unit','total','B_total','pass_full']].copy()
        labels={'C1':'1A','C2':'2A','C3':'3A','C4':'4A','E1':'B1','E2':'B2','E3':'B3','E4':'N','W1':'W'}
        labels.update({'H'+str(i):'H'+str(j) for i,j in enumerate([1,3,4,2,5,6,7,9,8],1)})
        g['figure_label']=g.pkg.map(labels)
        assert len(g)==18 and set(g.pkg)==set(labels)
        g.to_csv(final/'inputs/GPX3_counts.csv',index=False)
        n=pd.read_csv(asset('control_by_probe.csv','work/GPX3_R345_TroutPy_v2/results'),dtype={'unit':str})
        n[['study','unit','pkg','probe','total']].to_csv(final/'inputs/negative_probe_totals.csv',index=False)
    invoke(final,'build.py')
    expected=['68acf88f7230d2e4cb44845d130aa0118e6f3d31daa450d8e69e65e7ec0c05d3',
              '57b1ff8f61478897081011b93693fdcd4388096661a376a1095d9c41134c4dac']
    for i,stage in enumerate([layout,final],1):
        for ext in ['png','pdf']:
            copy2(stage/f'figures/Figure_{i}.{ext}',out)
        digest=hashlib.sha256((out/f'Figure_{i}.png').read_bytes()).hexdigest()
        print('PNG',i,digest,'exact match' if digest==expected[i-1] else 'check renderer/version')
    copy2(final/'figures/Figure_2D_data.csv',out)
