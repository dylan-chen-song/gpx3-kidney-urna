"""Core outside-label localization metrics, same code for Slide1A and Slide2A (all FOVs).

Frozen conventions reused from prior approved rules:
- col=floor(x_local_px), row=4255-floor(y_local_px); no truncation of out-of-grid molecules
- signed distance = EDT(~mask) - EDT(mask), pixels * 0.120280945 um/px; outside = signed > 0
- 64/128 um square blocks, background = same-block other biological genes, molecule-weighted,
  negative probes excluded from biological background; 1000 within-FOV block resamples, seed 0
No cell-type annotation, no donor/disease inference, image support-domain metrics not computed here.
"""
import gzip, json, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

PX_UM = 0.120280945
NEG_PREFIX = 'NegPrb'
SEED = 0
BOOT = 1000
BLOCKS_UM = [64, 128]
SECRETED = ['IL32','IL18','IL11','IL6','IL1B','IL7','IL15','CXCL12','CXCL1','CXCL2','CCL2','CCL5','CCL20','CCL21','XCL1','TGFB1','TGFB2','BMP2','BMP4','BMP7','FGF1','FGF2','FGF7','VEGFA','VEGFB','VEGFC','PDGFA','PDGFB','ANGPT1','ANGPT2','HGF','MIF','SPP1','FN1','COL1A1','COL1A2','COL3A1','COL4A1','COL4A2','COL5A1','COL6A1','LUM','DCN','BGN','MGP','IGFBP1','IGFBP2','IGFBP3','IGFBP5','IGFBP7','REN','KNG1','TIMP1','TIMP2','SERPINE1','NID1','TNC','THBS1','THBS2','VTN','AZU1','ELANE','MPO','CTSG','CTSS','CTSB','LGALS1','LGALS3','LGALS9','NPPA','NPPB','ADM','SLPI','WFDC2','APOE','APOA1','C3','C1QA','C1QB','C1QC','SELENOP','GPX3','IL17A','IL17B','IL17F','IL23A','IL27','CSF1','CSF2','CSF3','KITLG','FLT3LG','IL2','IL4','IL5','IL10','IL13','IL21','IL22','IL33','IL36A','IL36G','IL1A','IL1RN','OAS3','IFNG','IFNB1','COL9A2']
CYTOSOL = ['KRT18','KRT19','KRT8','ANXA2','TUBB','GPX1','HSP90AB1','VIM']
CI_GENES = ['GPX3','GPX1','SELENOP','SOD1','SOD2']
COMPARATORS = ['GPX1','SELENOP','SOD1','SOD2']
CANDIDATES = ['GPX3','COL9A2','IL17A','RAMP1','IGFBP5','FABP4','MGP','AZU1','BGN','VTN']

CACHE = Path('data/GSE325587')
LABELS = {'1A': Path('data/GSE325587/CellLabels_slide1A'),
          '2A': Path('data/GSE325587/CellLabels_slide2A'),
          '3A': Path('data/GSE325587/CellLabels_slide3A'),
          '4A': Path('data/GSE325587/CellLabels_slide4A')}
TX = {'1A': CACHE/'GSE325587_Run5830_Slide1A_tx_file.csv.gz',
      '2A': CACHE/'GSE325587_Run5830_Slide2A_tx_file.csv.gz',
      '3A': CACHE/'GSE325587_Run5830_Slide3A_tx_file.csv.gz',
      '4A': CACHE/'GSE325587_Run5830_Slide4A_tx_file.csv.gz'}
OUT = {k: Path('results/core_rerun_out') for k in ['1A','2A','3A','4A']}

def run_slide(slide):
    t_start = time.perf_counter()
    labdir = LABELS[slide]
    fov_files = {int(p.stem.split('_F')[1]): p for p in labdir.glob('CellLabels_F*.tif')}
    # ---- stream transcript table, accumulate per-FOV point arrays ----
    fov_points = {}
    chunks = pd.read_csv(TX[slide], usecols=['fov','x_local_px','y_local_px','target'],
                         dtype={'fov':'int16','x_local_px':'float32','y_local_px':'float32','target':'category'},
                         chunksize=2_000_000)
    total_rows = 0
    for ch in chunks:
        total_rows += len(ch)
        for fov, sub in ch.groupby('fov', sort=False):
            f = int(fov)
            fov_points.setdefault(f, []).append(
                (sub.x_local_px.to_numpy(), sub.y_local_px.to_numpy(),
                 sub.target.cat.codes.to_numpy().astype('int32'), sub.target))
    # (chunk-safe remap below replaces the old first-chunk categories logic)
    # chunk-local category codes are NOT comparable across chunks: some chunks
    # have a shifted category order (rare target present/absent), which
    # misassigns every gene after the shift point. Remap each segment's codes
    # to a global union mapping before use.
    glob = {}
    for f in fov_points:
        for seg in fov_points[f]:
            for c in seg[3].cat.categories:
                if c not in glob:
                    glob[c] = len(glob)
    names = np.array(sorted(glob, key=lambda c: glob[c]))
    remap = {c: i for i, c in enumerate(names)}
    for f in fov_points:
        fixed = []
        for xs, ys, cs, tc in fov_points[f]:
            lut = np.array([remap[c] for c in tc.cat.categories])
            fixed.append((xs, ys, lut[cs]))
        fov_points[f] = (np.concatenate([p[0] for p in fixed]),
                         np.concatenate([p[1] for p in fixed]),
                         np.concatenate([p[2] for p in fixed]))
    cat_index = {c: i for i, c in enumerate(names)}

    # ---- per-FOV signed distance and aggregation ----
    per_gene = {}          # target -> [total, outside]
    per_fov_gene = {}      # (fov,target) -> [total, outside]
    block_rows = []        # rows: fov, bx, by, target_idx, n, n_out  (biological only)
    dist_rows = []         # fov, target -> signed distance quantiles (outside only)
    oob_total = 0
    fov_stats = []
    for f in sorted(fov_points):
        xs, ys, cs = fov_points[f]
        tif = fov_files.get(f)
        if tif is None:
            raise RuntimeError(f'missing CellLabels for fov {f}')
        labels = tifffile.imread(tif)
        mask = labels > 0
        signed = ndi.distance_transform_edt(~mask).astype(np.float32)
        signed -= ndi.distance_transform_edt(mask).astype(np.float32)
        col = np.floor(xs).astype('int32'); row = 4255 - np.floor(ys).astype('int32')
        oob = (col < 0) | (col > 4255) | (row < 0) | (row > 4255)
        oob_total += int(oob.sum())
        d = np.empty(len(xs), np.float32)
        d[~oob] = signed[row[~oob], col[~oob]]
        d[oob] = np.inf
        outside = d > 0
        is_neg = np.array([str(names[c]).startswith(NEG_PREFIX) for c in range(len(names))])
        neg_codes = np.where(is_neg)[0]
        is_neg_point = np.isin(cs, neg_codes)
        # per-gene totals/outside
        for c in np.unique(cs):
            sel = cs == c
            name = str(names[c])
            t, o = int(sel.sum()), int((sel & outside).sum())
            per_gene[name] = [per_gene.get(name, [0,0])[0] + t, per_gene.get(name, [0,0])[1] + o]
            k = (f, name); v = per_fov_gene.get(k, [0,0]); per_fov_gene[k] = [v[0]+t, v[1]+o]
        # signed-distance quantiles for outside biological points
        bio_out = outside & ~is_neg_point
        if bio_out.any():
            db = d[bio_out]
            dist_rows.append({'fov': f, 'n_out_bio': int(bio_out.sum()),
                              'q50_um': float(np.median(db)) * PX_UM,
                              'q90_um': float(np.quantile(db, .9)) * PX_UM})
        # 64/128 um blocks (biological genes only)
        x_um = np.floor(xs).astype('float64') * PX_UM
        y_um = row.astype('float64') * PX_UM
        bio = ~is_neg_point
        for bu in BLOCKS_UM:
            bx = np.floor(x_um / bu).astype('int32'); by = np.floor(y_um / bu).astype('int32')
            df = pd.DataFrame({'bx': bx[bio], 'by': by[bio], 'c': cs[bio],
                               'out': outside[bio].astype('int8')})
            agg = df.groupby(['bx','by','c'], sort=False).agg(n=('out','size'), n_out=('out','sum')).reset_index()
            for r in agg.itertuples(index=False):
                block_rows.append({'block_um': bu, 'fov': f, 'bx': int(r.bx), 'by': int(r.by),
                                   'target': str(names[r.c]), 'n': int(r.n), 'n_out': int(r.n_out)})
        fov_stats.append({'fov': f, 'points': int(len(xs)), 'outside_points': int(outside.sum()),
                          'outside_fraction': float(outside.mean())})
        del labels, mask, signed, d
    # ---- local background expected and excess (point estimates, all genes) ----
    # block totals across ALL biological genes computed once, then per-gene subtraction;
    # each gene has at most one row per block (aggregated above)
    blocks = pd.DataFrame(block_rows)
    blocks['block_total_n'] = blocks.groupby(['block_um','fov','bx','by']).n.transform('sum')
    blocks['block_total_out'] = blocks.groupby(['block_um','fov','bx','by']).n_out.transform('sum')
    ok_mask = (blocks.block_total_n - blocks.n) > 0
    blocks['expected_contrib'] = np.where(
        ok_mask, blocks.n * (blocks.block_total_out - blocks.n_out) / (blocks.block_total_n - blocks.n), 0.0)
    blocks['den_contrib'] = np.where(ok_mask, blocks.n, 0.0)
    res_rows = []
    for (bu, name), s in blocks.groupby(['block_um','target']):
        den = float(s.den_contrib.sum())
        expected = float(s.expected_contrib.sum()) / den if den > 0 else np.nan
        gt, go = per_gene.get(name, [0, 0])
        frac = go/gt if gt else np.nan
        res_rows.append({'target': name, 'block_um': bu, 'total_n': gt, 'outside_n': go,
                         'outside_fraction': frac, 'expected_fraction': expected,
                         'excess_pp': (frac-expected)*100 if den>0 else np.nan,
                         'background_blocks_n': int(ok_mask[s.index].sum()),
                         'background_blocks_den_cells': den})
    res = pd.DataFrame(res_rows)
    # ---- bootstrap CIs for CI_GENES at both scales (pooled, within-FOV block resampling) ----
    rng = np.random.default_rng(SEED)
    boot_rows = []
    for bu in BLOCKS_UM:
        b = blocks[blocks.block_um == bu]
        # per-FOV block tables: index blocks, per-gene n/out arrays
        fov_block = {}
        for f, s in b.groupby('fov'):
            gb = s.groupby(['bx','by']).agg(n=('n','sum'), n_out=('n_out','sum')).reset_index()
            gmat = s.pivot_table(index=['bx','by'], columns='target', values='n', aggfunc='sum').fillna(0)
            omat = s.pivot_table(index=['bx','by'], columns='target', values='n_out', aggfunc='sum').fillna(0)
            gmat = gmat.reindex(gb[['bx','by']].set_index(['bx','by']).index)
            omat = omat.reindex(gb[['bx','by']].set_index(['bx','by']).index)
            fov_block[f] = (gb, gmat, omat)
        for gene in CI_GENES:
            fr = per_gene.get(gene,[0,0]); frac = fr[1]/fr[0] if fr[0] else np.nan
            excesses = np.empty(BOOT)
            for i in range(BOOT):
                num = 0.0; den = 0.0
                for f, (gb, gmat, omat) in fov_block.items():
                    B = len(gb)
                    pick = rng.integers(0, B, B)
                    gg = gmat[gene].to_numpy()[pick] if gene in gmat.columns else np.zeros(B)
                    oo = omat[gene].to_numpy()[pick] if gene in omat.columns else np.zeros(B)
                    nn = gb.n.to_numpy()[pick]; no = gb.n_out.to_numpy()[pick]
                    other_n = nn - gg; other_out = no - oo
                    ok = other_n > 0
                    num += float((gg[ok] * other_out[ok] / other_n[ok]).sum())
                    den += float(gg[ok].sum())
                if den > 0:
                    excesses[i] = (frac - num/den) * 100
                else:
                    excesses[i] = np.nan
            boot_rows.append({'block_um': bu, 'target': gene, 'excess_pp_point':
                              float(res[(res.target==gene)&(res.block_um==bu)].excess_pp.iloc[0]),
                              'ci_low_pp': float(np.nanpercentile(excesses, 2.5)),
                              'ci_high_pp': float(np.nanpercentile(excesses, 97.5)),
                              'boot_valid': int(np.isfinite(excesses).sum())})
    boot = pd.DataFrame(boot_rows)
    # ---- per-FOV fractions for key genes + ranks ----
    rows = []
    for (f, name), (t, o) in per_fov_gene.items():
        rows.append({'fov': f, 'target': name, 'total_n': t, 'outside_n': o,
                     'outside_fraction': o/t if t else np.nan})
    pf = pd.DataFrame(rows)
    wide = pf.pivot_table(index='fov', columns='target', values='outside_fraction')
    ranks = wide.rank(ascending=False, axis=1)
    key_cols = [c for c in CANDIDATES + COMPARATORS if c in wide.columns]
    rank_out = ranks[key_cols].copy()
    rank_out['n_genes_in_fov'] = wide.notna().sum(axis=1)
    med = wide.median(axis=1)
    above = {c: int((wide[c] > med).sum()) for c in key_cols}
    # ---- outputs ----
    outdir = OUT[slide]
    pd.DataFrame([[k,v[0],v[1], v[1]/v[0] if v[0] else np.nan] for k,v in sorted(per_gene.items())],
                 columns=['target','total_n','outside_n','outside_fraction']).to_csv(outdir/f'per_gene_core_slide{slide}_allFOV.csv', index=False)
    res.to_csv(outdir/f'local_excess_slide{slide}_allFOV.csv', index=False)
    boot.to_csv(outdir/f'bootstrap_CIs_slide{slide}.csv', index=False)
    pf.to_csv(outdir/f'per_FOV_gene_fractions_slide{slide}.csv', index=False)
    rank_out.reset_index().to_csv(outdir/f'per_FOV_ranks_slide{slide}.csv', index=False)
    pd.DataFrame(fov_stats).to_csv(outdir/f'per_FOV_stats_slide{slide}.csv', index=False)
    pd.DataFrame(dist_rows).to_csv(outdir/f'outside_distance_quantiles_slide{slide}.csv', index=False)
    checks = {'slide': slide, 'tx_total_rows': total_rows, 'aggregated_points': int(sum(v[0] for v in per_gene.values())),
              'count_conservation': total_rows == sum(v[0] for v in per_gene.values()),
              'n_fovs': len(fov_points), 'label_files': len(fov_files),
              'out_of_bounds_points': oob_total,
              'negative_probe_species': int(sum(1 for k in per_gene if k.startswith(NEG_PREFIX))),
              'negative_points': int(sum(v[0] for k,v in per_gene.items() if k.startswith(NEG_PREFIX))),
              'elapsed_seconds': time.perf_counter()-t_start}
    (outdir/f'validation_checks_slide{slide}.json').write_text(json.dumps(checks, indent=2))
    print(json.dumps(checks, indent=2))
    # quick GPX3 summary
    gpx = res[(res.target=='GPX3')]
    print(gpx.to_string(index=False))
    print(boot.to_string(index=False))

if __name__ == '__main__':
    run_slide(sys.argv[1])
