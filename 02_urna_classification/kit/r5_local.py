"""R5 single-unit, single-configuration aggregation. No model fitting or point relabelling.

Each row represents ONE spatial block, after pooling disjoint held-out folds.
Required columns: n, m (all GPX3 and all other biological points respectively),
y, z (their originally outside counts), o, u (GPX3 Other and unevaluable),
p, v (reference Other and unevaluable). Optional row['other_by_gene'] maps
non-GPX3 gene names to their Other counts in that block. The optional row['neg']
maps every designated negative probe to its Other count, including explicit zeros.
For entire units with unavailable control data pass probe_names=None. In that
case no background-adjusted estimates are returned. Counts must be corrected
before calling. Each row['block'] must be unique in the unit and hashable.
"""
from collections import defaultdict
from math import floor, fsum, isfinite

def require(condition, msg):
    if not condition:
        raise ValueError(msg)

def p99(values):
    a = sorted(values)
    require(len(a) > 0, "empty control panel")
    p = .99 * (len(a) - 1)
    i = floor(p)
    return a[i] + (p - i) * (a[min(i + 1, len(a)-1)] - a[i])

def _count(x):
    return isfinite(x) and x >= 0 and int(x) == x

def aggregate(rows, probe_names=None, *, conditional=False):
    """Default: Results 1 denominator. Conditional: compare among outside points."""
    probes = tuple(probe_names) if probe_names is not None else None
    if probes is not None:
        require(len(probes) > 0 and len(probes) == len(set(probes)), "bad control list")
    ctrl = {name:0 for name in probes or ()}
    seen = set()
    total = matched = outside = other = unknown = y_matched = 0
    e0 = eo = eu = 0.0
    nblocks = 0
    by = defaultdict(int)
    weighted = defaultdict(float)
    complete = True
    for row in rows:
        bid = row["block"]
        require(bid not in seen, "repeated block; combine folds first")
        seen.add(bid)
        vals = [row[k] for k in ("n","m","y","z","o","p","u","v")]
        require(all(_count(x) for x in vals), "non-integer, negative or missing count")
        n,m,y,z,o,p,u,v = map(int,vals)
        require(o+u <= y <= n and p+v <= z <= m, "non-nested events")
        if conditional:
            n,m = y,z
        total += n
        if n == 0 or m == 0:
            continue
        nblocks += 1
        matched += n
        y_matched += y
        other += o
        unknown += u
        outside += z
        w = n/m
        e0 += w*z
        eo += w*p
        eu += w*v
        if probes is not None:
            neg = row["neg"]
            require(set(neg) == set(ctrl), "all probe IDs required, including measured zeros")
            for name in probes:
                require(_count(neg[name]), "invalid control count")
                ctrl[name] += int(neg[name])
        gene = row.get("other_by_gene")
        if gene is None:
            complete = False
        else:
            require("GPX3" not in gene and all(_count(x) for x in gene.values())
                    and sum(gene.values()) == p, "reference pool mismatch")
            for name, count in gene.items():
                by[name] += int(count)
                weighted[name] += w*int(count)
    out = dict(denominator="outside" if conditional else "all",total=total,D=matched,
               blocks=nblocks,coverage=matched/total if total else None,
               matched_outside=y_matched,reference_outside=outside,
               O=other,U=unknown,expected_O=eo,expected_U=eu)
    if not matched:
        return dict(out,status="no_matched_blocks")
    scale = 100/matched
    out.update(status="ok" if probes is not None else "no_controls",
               obs_O_pct=scale*other,exp_O_pct=scale*eo,
               delta_other_pp=scale*(other-eo),delta_U_pp=scale*(unknown-eu),
               delta_cell_like_pp=scale*((y_matched-other-unknown)-(e0-eo-eu)),
               delta_raw_pp=None if conditional else scale*(y_matched-e0),
               expected_raw=None if conditional else e0)
    if probes is None:
        return out
    out["probe_other"] = ctrl
    for name,b in [("p99",p99(ctrl.values())),("max",max(ctrl.values())),
                   ("mean",fsum(ctrl.values())/len(ctrl))]:
        residual = max(0.,other-b)
        stress = scale*(residual-eo)
        res = dict(B=b, residual=residual, obs_pct=scale*residual, delta_one_pp=stress)
        if complete:
            es = fsum(weighted[g]*max(0.,1-b/by[g]) for g in by if by[g])
            require(-1e-7 <= es <= eo+1e-7, "reference adjustment out of range")
            res.update(expected_sym=es,exp_sym_pct=scale*es,delta_sym_pp=scale*(residual-es))
        out[name] = res
    return out
