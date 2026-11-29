# S71b: compound-level aggregation of LINCS connectivity with the EGR3 signature.
# Method: median concordance per compound across all instances; empirical percentile vs all compounds;
#         permutation null for compound-level statistics.
import json
import numpy as np
from pathlib import Path
from scipy.stats import fisher_exact
import re

OUT = Path(r'E:\虚拟细胞论著投稿\revision_work\reanalysis')
CACHE = OUT / 'lincs_cache'

def load_lib(name):
    lib = {}
    for ln in open(CACHE / f'{name}.gmt', encoding='utf-8', errors='replace'):
        parts = ln.rstrip('\n').split('\t')
        if len(parts) > 3:
            lib[parts[0]] = set(g for g in parts[2:] if g)
    return lib

up = load_lib('LINCS_L1000_Chem_Pert_up')
dn = load_lib('LINCS_L1000_Chem_Pert_down')

d = np.load(r'E:\虚拟细胞论著投稿\revision_work\github_update\dfu-vcell-reproducibility\data\perturb_V3.npz', allow_pickle=True)
M, tfs, genes = d['M'], d['tfs'], d['genes']
v = M[np.where(tfs == 'EGR3')[0][0]].astype(float)
order = np.argsort(v)[::-1]
NSET = 150
egr3_up = set(str(genes[j]) for j in order[:NSET])
egr3_dn = set(str(genes[j]) for j in order[-NSET:])

BG = 20000
def enrich(sigset, termset):
    inter = len(sigset & termset)
    if inter == 0: return 0.0
    a = inter; b = len(sigset) - inter; c = len(termset) - inter; dd = BG - a - b - c
    _, p = fisher_exact([[a, b], [c, dd]], alternative='greater')
    return float(-np.log10(p + 1e-300))

def parse_compound(term):
    # format: 'CPC001 HA1E 24H-trichostatin a-10.0' -> 'trichostatin a'
    m = re.match(r'\S+\s+\S+\s+\d+H-(.+)-[\d.]+$', term)
    if m: return m.group(1).strip().lower()
    parts = term.split('-')
    if len(parts) >= 3: return '-'.join(parts[1:-1]).strip().lower()
    return term.lower()

instances = {}
for t in up:
    if t not in dn: continue
    u, dwn = up[t], dn[t]
    if len(u) < 10 or len(dwn) < 10: continue
    s1 = enrich(egr3_up, u); s2 = enrich(egr3_dn, dwn)
    s3 = enrich(egr3_up, dwn); s4 = enrich(egr3_dn, u)
    comp = parse_compound(t)
    instances.setdefault(comp, []).append((s1 + s2) - (s3 + s4))
print('compounds parsed:', len(instances))

# compound-level statistic: median concordance across instances
comp_stats = {c: dict(median=float(np.median(vs)), max=float(np.max(vs)), n=len(vs)) for c, vs in instances.items() if len(vs) >= 2}
meds = np.array([x['median'] for x in comp_stats.values()])
print('compound median distribution: mean', meds.mean().round(3), 'sd', meds.std().round(3), 'p95', np.percentile(meds, 95).round(3), 'max', meds.max().round(3))

targets = ['trichostatin a', 'resveratrol', 'pirfenidone', 'metformin', 'metformin hydrochloride', 'zinc acexamate', 'vorinostat']
res = {}
meds_sorted = sorted(meds)
for tg in targets:
    if tg in comp_stats:
        st = comp_stats[tg]
        pct = float((meds < st['median']).mean())
        res[tg] = dict(**st, percentile=pct)
        print(f'{tg}: median concord {st["median"]:+.3f} (n={st["n"]}, percentile {pct:.3f}, max inst {st["max"]:.2f})')
    else:
        exact = [c for c in comp_stats if tg in c or c in tg]
        if exact:
            for c in exact:
                st = comp_stats[c]
                pct = float((meds < st['median']).mean())
                res[c] = dict(**st, percentile=pct)
                print(f'{c} (matched for {tg}): median {st["median"]:+.3f} pct {pct:.3f}')
        else:
            res[tg] = dict(present_in_lincs=False)
            print(f'{tg}: NOT PRESENT in LINCS L1000')

# permutation null for compound-level median: shuffle EGR3 gene sets
rng = np.random.default_rng(1)
pool = sorted(set().union(*[up[t] for t in list(up)[:3000]]))
# restrict permutation to a manageable subset of instances for speed
sub_comps = {c: vs for c, vs in list(instances.items()) if c in ['trichostatin a', 'vorinostat', 'resveratrol']}
# simpler: null distribution of median-of-k concordances using random signatures on same instance sets
null_medians = {c: [] for c in sub_comps}
term_index = list(up.keys())
for rep in range(20):
    ru = set(rng.choice(pool, NSET, replace=False))
    rd = set(rng.choice(pool, NSET, replace=False))
    for comp in sub_comps:
        vals = []
        cnt = 0
        for t in up:
            if parse_compound(t) != comp or t not in dn: continue
            u, dwn = up[t], dn[t]
            if len(u) < 10 or len(dwn) < 10: continue
            s1 = enrich(ru, u); s2 = enrich(rd, dwn); s3 = enrich(ru, dwn); s4 = enrich(rd, u)
            vals.append((s1 + s2) - (s3 + s4))
        if vals:
            null_medians[comp].append(float(np.median(vals)))
print('null medians (random signature, same instance sets):')
nullsum = {}
for comp, arr in null_medians.items():
    arr = np.array(arr)
    nullsum[comp] = dict(null_mean=float(arr.mean()), null_max=float(arr.max()), null_p95=float(np.percentile(arr, 95)))
    print(f'  {comp}: null mean {arr.mean():+.3f}, p95 {np.percentile(arr,95):.3f}, max {arr.max():.3f} vs observed {comp_stats[comp]["median"]:+.3f}')

# top concordant compounds overall
top = sorted(comp_stats.items(), key=lambda kv: -kv[1]['median'])[:25]
print('\ntop 25 concordant compounds with EGR3 signature (median across instances):')
for c, st in top:
    print(f'  {c}: {st["median"]:+.3f} (n={st["n"]})')

out = dict(compound_stats={c: comp_stats[c] for c in list(comp_stats)[:0]},
           targets=res, null_medians=nullsum,
           top25=[(c, st['median'], st['n']) for c, st in top],
           distribution=dict(mean=float(meds.mean()), sd=float(meds.std()), p95=float(np.percentile(meds, 95)), max=float(meds.max())))
json.dump(out, open(OUT / 'S71b_compound_connectivity.json', 'w'), indent=1)
print('saved S71b_compound_connectivity.json')
