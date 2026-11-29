# S71: independent verification of the original Figure 5B drug-connectivity claims as a scientific hypothesis.
# Claims: trichostatin A 0.82, resveratrol 0.79, pirfenidone 0.76, metformin 0.69, zinc acexamate 0.65
#   concordance with the EGR3 reparative program, "screened against CMap and LINCS L1000".
# Method (fully reproducible, public data only):
#   1. EGR3 perturbation signature from Southard CRISPRa deposited matrices (perturb_V3.npz): top/bottom 150 genes.
#   2. LINCS L1000 chemical perturbation up/down gene-set libraries (Enrichr, Broad Institute).
#   3. Concordance score per compound instance: Fisher enrichment combining
#      (EGR3-up in drug-up) + (EGR3-down in drug-down) [concordant] minus (EGR3-up in drug-down)+(EGR3-down in drug-up) [discordant].
#   4. Aggregate per compound across instances (median of best cell-line instances); null distribution from random gene sets.
import json, time
import numpy as np
import urllib.request
from pathlib import Path
from scipy.stats import fisher_exact

OUT = Path(r'E:\虚拟细胞论著投稿\revision_work\reanalysis')
CACHE = OUT / 'lincs_cache'
CACHE.mkdir(exist_ok=True)

def fetch_library(name):
    fp = CACHE / f'{name}.gmt'
    if fp.exists() and fp.stat().st_size > 1000:
        print('cached', name)
    else:
        url = f'https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName={name}'
        print('downloading', name, '...')
        req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=600) as r, open(fp, 'wb') as f:
            f.write(r.read())
        print('  size:', fp.stat().st_size // 1024, 'KB')
    lib = {}
    for ln in open(fp, encoding='utf-8', errors='replace'):
        parts = ln.rstrip('\n').split('\t')
        if len(parts) > 3:
            lib[parts[0]] = set(g for g in parts[2:] if g)
    print(' ', name, 'terms:', len(lib))
    return lib

# 1. EGR3 signature
d = np.load(r'E:\虚拟细胞论著投稿\revision_work\github_update\dfu-vcell-reproducibility\data\perturb_V3.npz', allow_pickle=True)
M, tfs, genes = d['M'], d['tfs'], d['genes']
v = M[np.where(tfs == 'EGR3')[0][0]].astype(float)
order = np.argsort(v)[::-1]
NSET = 150
egr3_up = set(str(genes[j]) for j in order[:NSET])
egr3_dn = set(str(genes[j]) for j in order[-NSET:])
print('EGR3-up n=', len(egr3_up), 'top:', sorted(list(egr3_up))[:5])

# 2. LINCS libraries
up = fetch_library('LINCS_L1000_Chem_Pert_up')
dn = fetch_library('LINCS_L1000_Chem_Pert_down')

BG = 20000  # approximate human gene universe for Fisher test

def enrich_overlap(sigset, termset):
    inter = len(sigset & termset)
    if inter == 0:
        return 0.0, 1.0
    # one-sided Fisher exact for enrichment
    a = inter
    b = len(sigset) - inter
    c = len(termset) - inter
    dd = BG - a - b - c
    odds, p = fisher_exact([[a, b], [c, dd]], alternative='greater')
    return float(-np.log10(p + 1e-300)), float(p)

# 3. score every drug instance
# term names look like 'DRUGNAME cellline dose' — inspect format
sample_terms = list(up.keys())[:5]
print('sample terms:', sample_terms)

def compound_of(term):
    # Enrichr LINCS format: e.g. 'trichostatin A MCF7 10um' variants; use first tokens heuristically
    # safer: split and drop trailing cell-line/dose tokens
    return term

results = {}
t0 = time.time()
common_terms = set(up.keys()) & set(dn.keys())
print('instances with both up and down:', len(common_terms), 'of', len(up), 'up terms')
use_terms = common_terms if len(common_terms) > 100 else set(up.keys())
scores = []
for t in use_terms:
    u = up.get(t, set()); dwn = dn.get(t, set())
    if len(u) < 10 or len(dwn) < 10:
        continue
    s1, p1 = enrich_overlap(egr3_up, u)      # concordant up
    s2, p2 = enrich_overlap(egr3_dn, dwn)    # concordant down
    s3, p3 = enrich_overlap(egr3_up, dwn)    # discordant
    s4, p4 = enrich_overlap(egr3_dn, u)      # discordant
    concord = (s1 + s2) - (s3 + s4)          # signed concordance statistic
    scores.append((t, concord, s1, s2, s3, s4, len(u), len(dwn)))
print('scored instances:', len(scores), 'in', round(time.time() - t0, 1), 's')

# 4. extract compound name: LINCS terms in enrichr look like 'LINCSCP-1234' or drug name first token groups
# inspect a few names that contain our target compounds
targets = ['trichostatin', 'resveratrol', 'pirfenidone', 'metformin', 'zinc', 'vorinostat', 'acexamate']
found = {t: [] for t in targets}
for term, concord, s1, s2, s3, s4, lu, ld in scores:
    tl = term.lower()
    for tg in targets:
        if tg in tl:
            found[tg].append((term, concord, s1, s2, s3, s4))
for tg in targets:
    print(tg, 'instances found:', len(found[tg]))
    for x in sorted(found[tg], key=lambda z: -z[1])[:5]:
        print('   ', x[0][:80], 'concord', round(x[1], 2))

# null: random gene sets same size
rng = np.random.default_rng(0)
allg = set()
for t in list(use_terms)[:2000]:
    allg |= up.get(t, set())
allg = sorted(allg)
print('background gene pool:', len(allg))
nulls = []
pool_terms = list(use_terms)[:500]
for rep in range(30):
    ru = set(rng.choice(allg, NSET, replace=False))
    rd = set(rng.choice(allg, NSET, replace=False))
    for t in pool_terms[:200]:
        u = up.get(t, set()); dwn = dn.get(t, set())
        if len(u) < 10 or len(dwn) < 10: continue
        s1, _ = enrich_overlap(ru, u); s2, _ = enrich_overlap(rd, dwn)
        s3, _ = enrich_overlap(ru, dwn); s4, _ = enrich_overlap(rd, u)
        nulls.append((s1 + s2) - (s3 + s4))
nulls = np.array(nulls)
print('null concordance: mean', nulls.mean().round(3), 'sd', nulls.std().round(3), 'p95', np.percentile(nulls, 95).round(2), 'max', nulls.max().round(2))

out = dict(
    egr3_up_genes=sorted(egr3_up), egr3_dn_genes=sorted(egr3_dn),
    n_instances_scored=len(scores),
    null_mean=float(nulls.mean()), null_sd=float(nulls.std()), null_p95=float(np.percentile(nulls, 95)), null_max=float(nulls.max()),
    targets={tg: sorted([(x[0], float(x[1]), float(x[2]), float(x[3]), float(x[4]), float(x[5])) for x in found[tg]], key=lambda z: -z[1]) for tg in targets},
    top_instances=sorted([(t, float(c)) for t, c, *_ in scores], key=lambda z: -z[1])[:40],
    bottom_instances=sorted([(t, float(c)) for t, c, *_ in scores], key=lambda z: z[1])[:20],
)
json.dump(out, open(OUT / 'S71_drug_connectivity_verify.json', 'w'), indent=1)
print('saved S71_drug_connectivity_verify.json')
