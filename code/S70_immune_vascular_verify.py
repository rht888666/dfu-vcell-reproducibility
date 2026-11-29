# S70: independent verification of the original Figure 5C claims as scientific hypotheses.
# Claims under test (from original submission text):
#   C1: non-healing DFU wound beds are 'dominated by' M1 macrophages (fraction 0.48) and neutrophils (fraction 0.42)
#   C2: higher fibroblast EGR3/matrix activity associates with higher M2 macrophage and capillary (endothelial) fractions
#       and lower neutrophil/M1 fractions across libraries
# Data: GSE165816_states.h5ad (94,325 wound-bed cells, cell_type_auto broad labels), marker-based subscoring.
# Method: library-level fractions, exact two-sided permutation tests (healed vs not_healed), Spearman correlations.
# This script is verification-only and NOT part of the revised manuscript pipeline.
import json
import numpy as np
import pandas as pd
import anndata as ad
from itertools import combinations
from pathlib import Path

OUT = Path(r'E:\虚拟细胞论著投稿\revision_work\reanalysis')
print('loading states object...')
a = ad.read_h5ad(r'E:\虚拟细胞论著投稿\10_DFU_Dataset\dfu_outcome_dataset\GSE165816_states.h5ad')
print('loaded', a.shape)

# --- normalize: check if X looks like raw counts
X = a.X
samp = X[:200].sum(axis=1)
print('sample library sizes (first cells):', np.asarray(samp).ravel()[:5])

# log-normalize to 10k (manual implementation of scanpy normalize_total + log1p)
import scipy.sparse as sp
Xn = a.X.tocsr()
rs = np.asarray(Xn.sum(axis=1)).ravel()
rs[rs == 0] = 1.0
scale = sp.diags(1e4 / rs)
a.X = (scale @ Xn)
a.X.data = np.log1p(a.X.data)

varg = pd.Index(a.var_names)
def gidx(g):
    return varg.get_loc(g)

def score_genes(genes):
    idx = [gidx(g) for g in genes if g in varg]
    M = a[:, idx].X
    if hasattr(M, 'toarray'):
        M = M.toarray()
    return M.mean(axis=1)

# z-score helper across all cells
def zscore(v):
    v = np.asarray(v, dtype=float)
    return (v - v.mean()) / (v.std() + 1e-12)

print('scoring marker programs...')
scores = {
    'M1': zscore(score_genes(['IL1B', 'TNF', 'CXCL8', 'NLRP3', 'CD86'])),
    'M2': zscore(score_genes(['MRC1', 'CD163', 'MSR1', 'CCL18', 'MERTK'])),
    'neutrophil': zscore(score_genes(['S100A8', 'S100A9', 'CSF3R'])),
    'macrophage': zscore(score_genes(['CD68', 'CD14', 'LYZ', 'C1QA', 'C1QB'])),
    'endothelial': zscore(score_genes(['PECAM1', 'VWF', 'KDR', 'EGFL7', 'PLVAP'])),
    'tcell': zscore(score_genes(['CD3D', 'CD3E'])),
}
obs = a.obs.copy()
obs['ctypes'] = obs['cell_type_auto'].astype(str)
for k in scores:
    obs['z_' + k] = scores[k]

# --- subclassify immune cells
imm = obs['ctypes'] == 'Immune'
print('immune cells:', imm.sum())
zM1 = obs['z_M1'].values; zM2 = obs['z_M2'].values; zNeu = obs['z_neutrophil'].values
zMac = obs['z_macrophage'].values; zT = obs['z_tcell'].values

sub = np.full(len(obs), 'other', dtype=object)
# rules within immune compartment
imm_idx = np.where(imm)[0]
for i in imm_idx:
    if zNeu[i] > 1.0 and zNeu[i] > zMac[i]:
        sub[i] = 'neutrophil'
    elif zT[i] > 1.0 and zT[i] > zMac[i] and zT[i] > zNeu[i]:
        sub[i] = 'tcell'
    elif zMac[i] > 0.5:
        if zM2[i] > zM1[i]:
            sub[i] = 'macro_M2lean'
        else:
            sub[i] = 'macro_M1lean'
    else:
        sub[i] = 'immune_other'
obs['immune_sub'] = sub
print(pd.Series(sub[imm_idx]).value_counts())

# --- per-library fractions
rows = []
for sid, grp in obs.groupby('sample_id'):
    n = len(grp)
    out = grp['outcome'].iloc[0]
    tc = grp['tissue_class'].iloc[0] if 'tissue_class' in grp else '?'
    fr = {}
    for ct in ['Fibroblast', 'Endothelial', 'Immune', 'Keratinocyte']:
        fr['frac_' + ct] = float((grp['ctypes'] == ct).mean())
    imsub = grp[grp['ctypes'] == 'Immune']
    nimm = len(imsub)
    for s in ['neutrophil', 'macro_M1lean', 'macro_M2lean', 'tcell', 'immune_other']:
        fr['immfrac_' + s] = float((imsub['immune_sub'] == s).mean()) if nimm else np.nan
        fr['allfrac_' + s] = float((grp['immune_sub'] == s).mean())
    rows.append(dict(sample_id=sid, outcome=out, tissue_class=tc, n_cells=n, n_immune=nimm, **fr))
lib = pd.DataFrame(rows)
print(lib[['sample_id', 'outcome', 'n_cells']].head())

# --- fibroblast EGR3 expression + F7e program per library
print('computing fibroblast EGR3 / F7e per library...')
e_idx = gidx('EGR3')
f7e_genes = ['COL1A1', 'COL1A2', 'COL3A1', 'FN1', 'POSTN', 'LOX']
f7e_idx = [gidx(g) for g in f7e_genes if g in varg]
fib = obs['ctypes'] == 'Fibroblast'
fib_idx = np.where(fib)[0]
Xf = a[fib_idx]
# mean log-normalized expression
eg = np.asarray(Xf[:, e_idx].X.todense()).ravel() if hasattr(Xf[:, e_idx].X, 'todense') else np.asarray(Xf[:, e_idx].X).ravel()
Fm = Xf[:, f7e_idx].X
Fm = Fm.toarray() if hasattr(Fm, 'toarray') else np.asarray(Fm)
# z-score F7e genes across fibroblasts then average
Fz = (Fm - Fm.mean(0)) / (Fm.std(0) + 1e-12)
f7e = Fz.mean(1)
fibmeta = obs.iloc[fib_idx].copy()
fibmeta['EGR3expr'] = eg
fibmeta['F7e'] = f7e
per_lib = fibmeta.groupby('sample_id').agg(EGR3_mean=('EGR3expr', 'mean'), EGR3_pct=('EGR3expr', lambda v: float((v > 0).mean())), F7e_mean=('F7e', 'mean'))
lib = lib.merge(per_lib, on='sample_id', how='left')

# ulcer libraries only
ulc = lib[lib['outcome'].isin(['healed', 'not_healed'])].copy()
print('ulcer libraries:', len(ulc), 'healed:', (ulc.outcome == 'healed').sum(), 'not_healed:', (ulc.outcome == 'not_healed').sum())

def exact_test(vals, labels):
    vals = np.asarray(vals, dtype=float); labels = np.asarray(labels)
    mask = ~np.isnan(vals)
    vals = vals[mask]; labels = labels[mask]
    a1 = vals[labels == 'healed']; a2 = vals[labels == 'not_healed']
    if len(a1) < 2 or len(a2) < 2:
        return dict(diff=np.nan, p=np.nan, n1=len(a1), n2=len(a2))
    obsd = a1.mean() - a2.mean()
    n1 = len(a1); n = len(vals)
    cnt = 0; tot = 0
    for comb in combinations(range(n), n1):
        m = np.zeros(n, bool); m[list(comb)] = True
        d = vals[m].mean() - vals[~m].mean()
        tot += 1
        if abs(d) >= abs(obsd) - 1e-12:
            cnt += 1
    return dict(diff=float(obsd), p=float(cnt / tot), n1=n1, n2=len(a2), healer_mean=float(a1.mean()), nonhealer_mean=float(a2.mean()))

results = {'cell_counts': {'total_cells': int(len(obs)), 'immune_cells': int(imm.sum()),
                           'immune_subtype_counts': pd.Series(sub[imm_idx]).value_counts().to_dict()},
           'library_table': lib.to_dict('records'),
           'tests': {}}
print('running exact tests (healed vs not_healed ulcer libraries)...')
for var in ['frac_Fibroblast', 'frac_Endothelial', 'frac_Immune', 'allfrac_neutrophil', 'allfrac_macro_M1lean', 'allfrac_macro_M2lean', 'allfrac_tcell', 'immfrac_neutrophil', 'immfrac_macro_M1lean', 'immfrac_macro_M2lean', 'EGR3_mean', 'EGR3_pct', 'F7e_mean']:
    r = exact_test(ulc[var].values, ulc['outcome'].values)
    results['tests'][var] = r
    print(f'  {var}: diff {r["diff"]:+.4f} p={r.get("p", np.nan):.4f} (healed {r.get("healer_mean", np.nan):.3f} vs nonhealed {r.get("nonhealer_mean", np.nan):.3f})')

# --- correlations across ulcer libraries: fibroblast EGR3/F7e vs immune/vascular fractions
print('cross-library Spearman correlations...')
from scipy.stats import spearmanr
cors = {}
for x in ['EGR3_mean', 'F7e_mean']:
    for y in ['allfrac_neutrophil', 'allfrac_macro_M1lean', 'allfrac_macro_M2lean', 'immfrac_macro_M2lean', 'immfrac_macro_M1lean', 'frac_Endothelial', 'frac_Immune']:
        m = ~(ulc[x].isna() | ulc[y].isna())
        if m.sum() >= 5:
            rho, p = spearmanr(ulc.loc[m, x], ulc.loc[m, y])
            cors[f'{x}__vs__{y}'] = dict(rho=float(rho), p=float(p), n=int(m.sum()))
            print(f'  {x} vs {y}: rho {rho:+.3f} p={p:.4f} n={m.sum()}')
results['correlations'] = cors

json.dump(results, open(OUT / 'S70_immune_vascular_verify.json', 'w'), indent=1)
lib.to_csv(OUT / 'S70_library_immune_fractions.csv', index=False)
print('saved S70_immune_vascular_verify.json')
