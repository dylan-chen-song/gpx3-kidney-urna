"""Core outside-label localization metrics for polygon-based CosMx packages.

Same frozen metric definitions as the Calgary runs (core_metrics.py):
- col=floor(x_local_px+dx), row=floor(y_local_px+dy), top-down y, no flip;
- per-FOV offset (dx,dy) auto-estimated from nuclear markers (MALAT1/NEAT1)
- signed distance = EDT(~mask) - EDT(mask) * PX_UM; outside = signed > 0
- 64/128um square blocks; background = same-block other biological genes,
  molecule-weighted; negative probes excluded from biological background
- 1000 within-FOV block resamples, seed 0
Only difference: cell mask rasterized from AtoMx-exported cell polygons.
"""
import gzip, json, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import ndimage as ndi
from PIL import Image, ImageDraw

PX_UM=0.120280945; NEG_PREFIXES=('NegPrb','Negative','SystemControl','Blank'); SEED=0; BOOT=1000; BLOCKS_UM=[64,128]
SECRETED=['IL32','IL18','IL11','IL6','IL1B','IL7','IL15','CXCL12','CXCL1','CXCL2','CCL2','CCL5','CCL20','CCL21','XCL1','TGFB1','TGFB2','BMP2','BMP4','BMP7','FGF1','FGF2','FGF7','VEGFA','VEGFB','VEGFC','PDGFA','PDGFB','ANGPT1','ANGPT2','HGF','MIF','SPP1','FN1','COL1A1','COL1A2','COL3A1','COL4A1','COL4A2','COL5A1','COL6A1','LUM','DCN','BGN','MGP','IGFBP1','IGFBP2','IGFBP3','IGFBP5','IGFBP7','REN','KNG1','TIMP1','TIMP2','SERPINE1','NID1','TNC','THBS1','THBS2','VTN','AZU1','ELANE','MPO','CTSG','CTSS','CTSB','LGALS1','LGALS3','LGALS9','NPPA','NPPB','ADM','SLPI','WFDC2','APOE','APOA1','C3','C1QA','C1QB','C1QC','SELENOP','GPX3','IL17A','IL17B','IL17F','IL23A','IL27','CSF1','CSF2','CSF3','KITLG','FLT3LG','IL2','IL4','IL5','IL10','IL13','IL21','IL22','IL33','IL36A','IL36G','IL1A','IL1RN','OAS3','IFNG','IFNB1','COL9A2']
CYTOSOL=['KRT18','KRT19','KRT8','ANXA2','TUBB','GPX1','HSP90AB1','VIM']
CI_GENES=['GPX3','GPX1','SELENOP','SOD1','SOD2']
CACHE=Path('data/GSE253439')
CACHE=Path(__import__('os').environ.get('GPX_CACHE',CACHE))
OUTDIR=Path('results/poly_rerun_out')

def detect_dims(fov, poly):
    # polygons give local px coords; FOV canvas size from max vertex + margin probe
    s=poly[poly.fov==fov]
    return s

def find_file(pkg, kind):
    for sep in ['-','_']:
        p=CACHE/f'{pkg}{sep}{kind}.csv.gz'
        if p.exists(): return p
    raise FileNotFoundError(kind+' for '+pkg)

def load_polygons(path):
    usecols=['fov','cellID','x_local_px','y_local_px']
    p=pd.read_csv(path, usecols=usecols, dtype={'fov':'int16','cellID':'int32',
        'x_local_px':'float32','y_local_px':'float32'})
    p=p.rename(columns={'cellID':'cell'})
    return p

def rasterize_fov(poly_f, W, H):
    """poly_f: DataFrame(x_local_px,y_local_px,cell). Returns bool mask HxW."""
    img=Image.new('1',(W,H),0); dr=ImageDraw.Draw(img)
    for cell,s in poly_f.groupby('cell'):
        pts=[(x,y) for x,y in zip(s.x_local_px.to_numpy(),s.y_local_px.to_numpy())]
        if len(pts)>=3: dr.polygon(pts,fill=1)
    return np.array(img,bool)

def estimate_offset(mask, xs, ys, prefer):
    """Find (dx,dy) maximizing fraction of points inside mask. Both tx and
    polygons use top-down y (no flip) in these exports, but some FOVs have a
    constant origin offset between the two frames; estimate it from nuclear
    markers when available, else all points."""
    if len(prefer)>=200: px,py=prefer
    else: px,py=xs,ys
    fpx=np.floor(px).astype('int32'); fpy=np.floor(py).astype('int32')
    best=(0.0,0,0)
    for dx in range(-512,513,16):
        for dy in range(-512,513,16):
            xx=fpx+dx; yy=fpy+dy
            ok=(xx>=0)&(xx<mask.shape[1])&(yy>=0)&(yy<mask.shape[0])
            if ok.sum()==0 or ok.mean()<0.5: continue
            frac=float(mask[yy[ok],xx[ok]].mean())
            if frac>best[0]: best=(frac,dx,dy)
    _,dx0,dy0=best
    for dx in range(dx0-16,dx0+17,2):
        for dy in range(dy0-16,dy0+17,2):
            xx=fpx+dx; yy=fpy+dy
            ok=(xx>=0)&(xx<mask.shape[1])&(yy>=0)&(yy<mask.shape[0])
            if ok.sum()==0: continue
            frac=float(mask[yy[ok],xx[ok]].mean())
            if frac>best[0]: best=(frac,dx,dy)
    _,dx0,dy0=best
    for dx in range(dx0-2,dx0+3):
        for dy in range(dy0-2,dy0+3):
            xx=fpx+dx; yy=fpy+dy
            ok=(xx>=0)&(xx<mask.shape[1])&(yy>=0)&(yy<mask.shape[0])
            if ok.sum()==0: continue
            frac=float(mask[yy[ok],xx[ok]].mean())
            if frac>best[0]: best=(frac,dx,dy)
    return best  # (containment, dx, dy)

def run(pkg):
    t0=time.perf_counter()
    tx=find_file(pkg,'tx_file')
    poly_path=find_file(pkg,'polygons')
    print('loading polygons...',flush=True)
    poly=load_polygons(poly_path)
    fov_dims={}
    for fov,s in poly.groupby('fov'):
        W=int(np.ceil(s.x_local_px.max()))+1; H=int(np.ceil(s.y_local_px.max()))+1
        fov_dims[int(fov)]=(W,H)    # stream tx; keep each chunk's own category list because chunk-local
    # category codes are NOT comparable across chunks (rare targets may be
    # absent from some chunks); remap to a global mapping afterwards
    fov_pts={}
    for ch in pd.read_csv(tx,usecols=['fov','x_local_px','y_local_px','target'],
        dtype={'fov':'int16','x_local_px':'float32','y_local_px':'float32','target':'category'},
        chunksize=2_000_000):
        for fov,sub in ch.groupby('fov',sort=False):
            fov_pts.setdefault(int(fov),[]).append(
                (sub.x_local_px.to_numpy(),sub.y_local_px.to_numpy(),
                 sub.target.cat.codes.to_numpy().astype('int32'),
                 np.array(sub.target.cat.categories)))
    glob={}
    for f in fov_pts:
        for seg in fov_pts[f]:
            for c in seg[3]:
                if c not in glob: glob[c]=len(glob)
    names=np.array(sorted(glob,key=lambda c:glob[c]))
    remap={c:i for i,c in enumerate(names)}
    for f in fov_pts:
        fixed=[]
        for xs,ys,cs,cats_arr in fov_pts[f]:
            lut=np.array([remap[c] for c in cats_arr])
            fixed.append((xs,ys,lut[cs]))
        fov_pts[f]=(np.concatenate([p[0] for p in fixed]),
                    np.concatenate([p[1] for p in fixed]),
                    np.concatenate([p[2] for p in fixed]))
    # use the standard CosMx canvas when all content fits (same as Calgary convention)
    for f in fov_dims:
        px=max(fov_pts[f][0].max(),poly[poly.fov==f].x_local_px.max())
        py=max(fov_pts[f][1].max(),poly[poly.fov==f].y_local_px.max())
        if px<=4256 and py<=4256: fov_dims[f]=(4256,4256)
    names=np.array(names); is_neg=np.array([str(n).startswith(NEG_PREFIXES) for n in names])
    neg_codes=np.where(is_neg)[0]
    cat_index={c:i for i,c in enumerate(names)}
    total=0; per_gene={}; block_rows=[]; fov_stats=[]; oob_total=0; offset_rows=[]
    nuc_names={'MALAT1','NEAT1'}
    for f in sorted(fov_pts):
        xs,ys,cs=fov_pts[f]; W,H=fov_dims[f]
        s=poly[poly.fov==f]
        mask=rasterize_fov(s,W,H)
        tstr=np.array([str(n) for n in names])
        nucsel=np.isin(cs,[cat_index.get(n,-1) for n in nuc_names if n in cat_index])
        fpx=np.floor(xs).astype('float64'); fpy=np.floor(ys).astype('float64')
        cont,dx,dy=estimate_offset(mask,fpx[nucsel],fpy[nucsel],(fpx[nucsel],fpy[nucsel]) if nucsel.sum()>=200 else (fpx,fpy))
        offset_rows.append({'fov':f,'dx':dx,'dy':dy,'nuclear_containment':cont,
                            'n_nuclear_pts':int(nucsel.sum())})
        signed=ndi.distance_transform_edt(~mask).astype(np.float32)
        signed-=ndi.distance_transform_edt(mask).astype(np.float32)
        col=np.floor(xs+dx).astype('int32'); row=np.floor(ys+dy).astype('int32')
        oob=(col<0)|(col>=W)|(row<0)|(row>=H); oob_total+=int(oob.sum())
        d=np.full(len(xs),np.inf,np.float32); d[~oob]=signed[row[~oob],col[~oob]]
        outside=d>0; total+=len(xs)
        is_neg_pt=np.isin(cs,neg_codes)
        for c in np.unique(cs):
            sel=cs==c; name=str(names[c])
            t,o=int(sel.sum()),int((sel&outside).sum())
            per_gene[name]=[per_gene.get(name,[0,0])[0]+t,per_gene.get(name,[0,0])[1]+o]
        x_um=col.astype('float64')*PX_UM
        y_um=row.astype('float64')*PX_UM
        bio=~is_neg_pt
        for bu in BLOCKS_UM:
            bx=np.floor(x_um/bu).astype('int32'); by=np.floor(y_um/bu).astype('int32')
            df=pd.DataFrame({'bx':bx[bio],'by':by[bio],'c':cs[bio],'out':outside[bio].astype('int8')})
            agg=df.groupby(['bx','by','c'],sort=False).agg(n=('out','size'),n_out=('out','sum')).reset_index()
            for r in agg.itertuples(index=False):
                block_rows.append({'block_um':bu,'fov':f,'bx':int(r.bx),'by':int(r.by),
                    'target':str(names[r.c]),'n':int(r.n),'n_out':int(r.n_out)})
        fov_stats.append({'fov':f,'points':int(len(xs)),'outside_points':int(outside.sum()),
                          'outside_fraction':float(outside.mean()),'W':W,'H':H})
        del mask,signed
    blocks=pd.DataFrame(block_rows)
    blocks['btn']=blocks.groupby(['block_um','fov','bx','by']).n.transform('sum')
    blocks['bto']=blocks.groupby(['block_um','fov','bx','by']).n_out.transform('sum')
    okm=(blocks.btn-blocks.n)>0
    blocks['ec']=np.where(okm,blocks.n*(blocks.bto-blocks.n_out)/(blocks.btn-blocks.n),0.0)
    blocks['dc']=np.where(okm,blocks.n,0.0)
    res_rows=[]
    for (bu,name),s in blocks.groupby(['block_um','target']):
        den=float(s.dc.sum())
        exp=float(s.ec.sum())/den if den>0 else np.nan
        gt,go=per_gene.get(name,[0,0]); frac=go/gt if gt else np.nan
        res_rows.append({'target':name,'block_um':bu,'total_n':gt,'outside_n':go,
            'outside_fraction':frac,'expected_fraction':exp,
            'excess_pp':(frac-exp)*100 if den>0 else np.nan})
    res=pd.DataFrame(res_rows)
    rng=np.random.default_rng(SEED); boot_rows=[]
    for bu in BLOCKS_UM:
        b=blocks[blocks.block_um==bu]
        fov_block={}
        for f,sb in b.groupby('fov'):
            gb=sb.groupby(['bx','by']).agg(n=('n','sum'),n_out=('n_out','sum')).reset_index()
            gmat=sb.pivot_table(index=['bx','by'],columns='target',values='n',aggfunc='sum').fillna(0)
            omat=sb.pivot_table(index=['bx','by'],columns='target',values='n_out',aggfunc='sum').fillna(0)
            gmat=gmat.reindex(gb[['bx','by']].set_index(['bx','by']).index)
            omat=omat.reindex(gb[['bx','by']].set_index(['bx','by']).index)
            fov_block[f]=(gb,gmat,omat)
        for gene in CI_GENES:
            fr=per_gene.get(gene,[0,0]); frac=fr[1]/fr[0] if fr[0] else np.nan
            ex=np.empty(BOOT)
            for i in range(BOOT):
                num=0.0;den=0.0
                for f,(gb,gmat,omat) in fov_block.items():
                    B=len(gb); pick=rng.integers(0,B,B)
                    gg=gmat[gene].to_numpy()[pick] if gene in gmat.columns else np.zeros(B)
                    oo=omat[gene].to_numpy()[pick] if gene in omat.columns else np.zeros(B)
                    nn=gb.n.to_numpy()[pick]; no=gb.n_out.to_numpy()[pick]
                    on=nn-gg; oo2=no-oo; k=on>0
                    num+=float((gg[k]*oo2[k]/on[k]).sum()); den+=float(gg[k].sum())
                ex[i]=(frac-num/den)*100 if den>0 else np.nan
            boot_rows.append({'block_um':bu,'target':gene,
                'excess_pp_point':float(res[(res.target==gene)&(res.block_um==bu)].excess_pp.iloc[0]),
                'ci_low_pp':float(np.nanpercentile(ex,2.5)),'ci_high_pp':float(np.nanpercentile(ex,97.5)),
                'boot_valid':int((~np.isnan(ex)).sum())})
    pd.DataFrame(offset_rows).to_csv(OUTDIR/f'per_FOV_offsets_{pkg}.csv',index=False)
    pd.DataFrame(boot_rows).to_csv(OUTDIR/f'bootstrap_CIs_{pkg}.csv',index=False)
    res.to_csv(OUTDIR/f'local_excess_{pkg}.csv',index=False)
    pg=pd.DataFrame([{'target':k,'total_n':v[0],'outside_n':v[1],
        'outside_fraction':v[1]/v[0] if v[0] else np.nan} for k,v in per_gene.items()])
    pg.to_csv(OUTDIR/f'per_gene_core_{pkg}.csv',index=False)
    pd.DataFrame(fov_stats).to_csv(OUTDIR/f'per_FOV_stats_{pkg}.csv',index=False)
    chk={'package':pkg,'tx_total_rows':total,'n_fovs':len(fov_pts),
         'count_conservation':total==int(pg.total_n.sum()),'oob':oob_total,
         'neg_species':int(sum(1 for n in names if str(n).startswith(NEG_PREFIXES))),
         'neg_points':int(pg[pg.target.str.startswith(NEG_PREFIXES)].total_n.sum()),
         'gpx3_in_panel':bool((pg.target=='GPX3').any()),
         'elapsed_seconds':time.perf_counter()-t0}
    json.dump(chk,open(OUTDIR/f'validation_checks_{pkg}.json','w'),indent=1)
    print(json.dumps(chk,indent=1),flush=True)
    del blocks,fov_pts,poly

if __name__=='__main__':
    OUTDIR.mkdir(exist_ok=True)
    for pkg in sys.argv[1:]: run(pkg)
