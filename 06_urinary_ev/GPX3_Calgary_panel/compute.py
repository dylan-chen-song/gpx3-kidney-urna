"""Reconstruct 989 target profiles for Calgary using frozen full-layer slide gates."""
from pathlib import Path
import pandas as pd
import numpy as np
import sys
root=Path(__file__).resolve().parent
I=root/'inputs'
R=root/'results'
R.mkdir(exist_ok=True)
def save(x,p):
    x.to_csv(p,index=False,encoding='utf-8-sig',float_format='%.15g')
if '--prepare' in sys.argv:
    a=root.parent.parent/'work/GPX3_allgenes_diffusion/results/by_unit_legacy.parquet'
    ref=pd.read_parquet(a,filters=[('study','=','Calgary')])
    group=ref.query("level=='sample_group'")[['pkg','unit','gene','total','outside','C','O','U']].rename(columns={'unit':'sample'})
    gate=ref.query("level=='package'")[['pkg','gene','total','B_total','fit_status','p']].copy()
    gate['keep']=(gate.total>gate.B_total)&gate.fit_status.eq('tested')&(gate.p<.05)
    old=pd.read_csv(root.parent/'GPX3_disease/inputs/gates.csv.gz').query("pkg.str.startswith('C')",engine='python')
    assert gate.set_index(['pkg','gene']).keep.sort_index().equals(old.set_index(['pkg','gene']).keep.sort_index())
    assert (group.groupby(['pkg','gene']).total.sum()==gate.set_index(['pkg','gene']).total.sort_index()).all()
    for col in ['total','outside','C','O','U']:
        assert np.array_equal(group.groupby(['pkg','gene'])[col].sum(),ref.query("level=='package'").set_index(['pkg','gene'])[col].sort_index())
    group.to_parquet(I/'counts.parquet',index=False)
    gate.to_parquet(I/'gates.parquet',index=False)
labs=pd.read_csv(I/'Calgary_FOV_labels.csv')
assert len(labs)==249 and not labs.duplicated(['pkg','fov']).any()
idcols=['pkg','sample','GSM','diagnosis','fovAnnotation']
labs=labs[idcols].drop_duplicates()
assert len(labs)==labs.GSM.nunique()==17
labs['group']=np.where(labs.diagnosis=='Control','Control','DKD')
g=pd.read_parquet(I/'gates.parquet')
s=pd.read_parquet(I/'counts.parquet').merge(labs,on=['pkg','sample'],validate='m:1').merge(g[['pkg','gene','keep']],on=['pkg','gene'],validate='m:1')
assert len(s)==989*17 and s.gene.nunique()==989 and not s.duplicated(['gene','GSM']).any()
assert len(g)==4*989 and s.total.sum()==69225850 and (s.total>0).all()
assert (s.outside==s.C+s.O+s.U).all() and (s.total>=s.outside).all()
s['panel_n']=s.groupby('GSM').total.transform('sum')
s['inside']=s.total-s.outside
s['retained']=s.O*s.keep
s['excluded']=s.O-s.retained
s['CPM']=s.total/s.panel_n*1e6
parts={'inside':'inside','extra':'retained','Other_raw':'O','Cell_like':'C','Unscored':'U','filtered_out':'excluded'}
for name,col in parts.items():
    s[name+'_pct']=s[col]/s.total*100
assert np.allclose(s[['inside_pct','extra_pct','Cell_like_pct','Unscored_pct','filtered_out_pct']].sum(axis=1),100)
assert np.allclose(s.groupby('GSM').CPM.sum(),1e6)
s=s.sort_values(['gene','GSM'],key=lambda col:col.replace({'GPX3':'!GPX3'})).reset_index(drop=True)
save(s[['gene','GSM','pkg','group','sample','fovAnnotation','diagnosis','panel_n','total','inside','C','U','O','keep','retained','excluded','CPM']+[k+'_pct' for k in parts]],R/'Calgary_patients.csv')
gene_order=s.gene.drop_duplicates().to_list()
def compare(t,name):
    f=t.groupby('group').GSM.nunique()
    assert f.Control==3 and f.DKD in (9,14)
    gt=g[g.pkg.isin(t.pkg.unique())]
    gg=gt.pivot(index='gene',columns='pkg',values='keep').loc[gene_order]
    v=pd.DataFrame(index=gg.index)
    v['passed_slides']=gg.sum(axis=1)
    v['gate_pattern']=gg.astype('int8').astype(str).agg(''.join,axis=1)
    for met in ['CPM']+[a+'_pct' for a in parts]:
        u=t.groupby(['gene','group'])[met].mean().unstack()
        v[met+'_Control']=u.Control
        v[met+'_DKD']=u.DKD
        v[met+('_delta' if met=='CPM' else '_delta_pp')]=u.DKD-u.Control
        if met=='CPM':
            v['CPM_change_pct']=100*(u.DKD/u.Control-1)
            v['CPM_log2FC']=np.log2(u.DKD/u.Control)
    assert v.shape[0]==989 and v.notna().all().all()
    for key in ['Control','DKD','delta_pp']:
        assert np.allclose(sum(v[c+'_pct_'+key] for c in ['inside','extra','Cell_like','Unscored','filtered_out']),0 if key=='delta_pp' else 100)
    save(v.reset_index(),R/name)
    print(name,v.loc['GPX3'].round(5).to_dict(),v.passed_slides.value_counts().to_dict())
    print('up/down/tied',[(k,int((v[k]>0).sum()),int((v[k]<0).sum()),int((v[k]==0).sum())) for k in ['CPM_delta','inside_pct_delta_pp','extra_pct_delta_pp']])
    return v
all17=compare(s,'Calgary_all_genes.csv')
same=compare(s[s.pkg!='C4'],'Calgary_shared_slides.csv')
if '--prepare' in sys.argv:
    old=pd.read_csv(root.parent/'GPX3_Calgary_DKD/results/biopsies.csv').set_index('GSM').sort_index()
    check=s[s.gene=='GPX3'].set_index('GSM').sort_index()
    assert np.allclose(old[['g_n','g_o','g_C','g_U','g_pass','CPM','Other_pct']],check[['total','outside','C','U','retained','CPM','extra_pct']])
    print('GPX3 matched across all 17 biopsies.')
