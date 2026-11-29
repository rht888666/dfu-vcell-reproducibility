# -*- coding: utf-8 -*-
"""
S12: 跨队列复现 —— GSE231643 独立验证 F6/F7 假设

GSE231643（Emory, Bhasin lab, PMID 39127092）：
  - 8 样本：H1-H5（Healer 5）+ NH1,NH2,NH4（NonHealer 3）
  - DFU 清创组织，3'v3.1 10x
  - 摘要明确报告：healing-DFU 富含 "Healing-associated Fibroblasts (HE-Fibro)"
    表达 CHI3L1(炎症), MMP13/ASPN(ECM重塑), NRG1/COL7A1(创面愈合)
  - **CHI3L1 和 ASPN 正是我们 F6/F7 marker 的基因** → 预先存在的独立对照

核心检验（预注册）：
  H1: Healer 的 F6 分数 > NonHealer
  H2: Healer 的 F7 分数 > NonHealer
  H3: HE-Fibro 基因（CHI3L1/MMP13/ASPN/NRG1/COL7A1）在 Healer 更高
  H0(阴性对照): F1/F5 在 Healer vs NonHealer 无差异

方法：与 S9-S11 完全相同的 marker 定义和 z-score 流程。
注意：GSE231643 是清创组织（debrided），与 GSE165816 的创面床（wound bed）可能不同。
"""
import json, warnings, tarfile, gzip, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.io as sio

warnings.filterwarnings('ignore')
ROOT = Path(r"C:/Users/Administrator/Desktop/虚拟细胞论著投稿")
OUT = ROOT / "17_DFU_VirtualCell_10plus"
G = ROOT / "10_DFU_Dataset" / "gse231643"

# 与 S9-S11 完全相同的 marker（保证可比性）
M = {
    'F1': ['COL13A1', 'COL23A1', 'SFRP2', 'CRABP1', 'WNT5A'],
    'F2': ['PI16', 'CD34', 'MFAP5', 'DPT', 'COL15A1', 'SERPINF1'],
    'F3': ['CCL19', 'CD74', 'HLA-DRA', 'CCL21', 'TNFSF13B', 'IL7R'],
    'F5': ['SCN7A', 'SOX10', 'PLP1', 'NGFR', 'S100B'],
    'F6': ['CXCL8', 'MMP3', 'CHI3L1', 'CXCL1', 'CCL2'],
    'F6i': ['IL6', 'CXCL1', 'CCL2', 'CXCL8', 'VEGFA'],
    'F7': ['LRRC15', 'SFRP4', 'ASPN', 'POSTN', 'CTHRC1', 'ACTA2', 'TAGLN'],
    'F7e': ['COL1A1', 'COL1A2', 'COL3A1', 'FN1', 'POSTN', 'LOX'],
    # 该研究自己的 HE-Fibro 基因（独立 marker）
    'HEFibro': ['CHI3L1', 'MMP13', 'ASPN', 'NRG1', 'COL7A1'],
}
FIB = ['DCN', 'LUM', 'PDGFRA', 'COL1A1', 'COL1A2', 'FAP', 'THY1']

# ---- 解压 ----
ex = G / "extracted"
if not ex.exists():
    ex.mkdir(parents=True)
tar = G / "GSE231643_RAW.tar"
if tar.exists() and not list(ex.glob("*.mtx.gz")):
    sz = tar.stat().st_size
    print(f'解压 tar（{sz:,} bytes）...')
    if sz < 300_000_000:
        print('⚠️ 警告：文件小于预期 371,927,040 bytes，可能未下载完整！')
    with tarfile.open(tar) as t:
        t.extractall(ex)
print('文件:', len(list(ex.iterdir())))

# ---- 读取 8 个样本 ----
files = sorted(list(ex.rglob("*.gz")) + list(ex.rglob("*.mtx")))
print(f'发现 {len(files)} 个文件')
# 按前缀分组
groups = {}
for f in files:
    n = f.name
    key = n.split('_')[0]           # GSM id
    if 'barcode' in n:
        groups.setdefault(key, {})['bc'] = f
    elif 'feature' in n or 'gene' in n:
        groups.setdefault(key, {})['ft'] = f
    elif n.endswith('.mtx') or n.endswith('.mtx.gz'):
        groups.setdefault(key, {})['mx'] = f

print(f'\n样本数: {len(groups)}')
for k, d in sorted(groups.items()):
    print(f'  {k}: {sorted(d.keys())}')

def read_sample(d):
    with gzip.open(d['ft'], 'rt') as fh:
        lines = [l.rstrip('\n').split('\t') for l in fh]
    genes = [l[1] if len(l) > 1 else l[0] for l in lines]
    with gzip.open(d['bc'], 'rt') as fh:
        bcs = [l.rstrip('\n') for l in fh]
    Mx = sio.mmread(str(d['mx'])).tocsr()   # (genes, cells)
    Mx = Mx.T.tocsr()                        # (cells, genes)
    return Mx, np.array(bcs), np.array(genes)

# 统一基因空间（取第一个样本的基因）
samples = {}
gene_ref = None
for k, d in sorted(groups.items()):
    if len(d) < 3:
        continue
    Mx, bc, gn = read_sample(d)
    if gene_ref is None:
        gene_ref = gn
    samples[k] = (Mx, bc, gn)
    print(f'  {k}: {Mx.shape[0]:,} cells × {Mx.shape[1]:,} genes')

ncell = sum(v[0].shape[0] for v in samples.values())
print(f'\n总细胞: {ncell:,}')

# ---- 组装成统一矩阵 ----
gi = {g: i for i, g in enumerate(gene_ref)}
mats, labs, pids = [], [], []
for k, (Mx, bc, gn) in sorted(samples.items()):
    # 对齐基因
    idx = np.array([gi.get(g, -1) for g in gn])
    keep = idx >= 0
    Xa = sp.csr_matrix((Mx.shape[0], len(gene_ref)), dtype=np.float32)
    Xa[:, idx[keep]] = Mx[:, keep]
    mats.append(Xa)
    labs.append(np.full(Xa.shape[0], k))
    pids.append(bc)
X = sp.vstack(mats).tocsr()
lab = np.concatenate(labs)
print(f'合并矩阵: {X.shape}')

# ---- 样本分组（H = Healer, NH = NonHealer）----
meta = pd.read_csv(G / "_meta.csv") if (G / "_meta.csv").exists() else None
# 从 GSM 映射（已从 esummary 获得）
GSM2GRP = {
    'GSM7295144': ('H1', 'Healer'), 'GSM7295145': ('H2', 'Healer'),
    'GSM7295146': ('H3', 'Healer'), 'GSM7295147': ('H4', 'Healer'),
    'GSM8278602': ('H5', 'Healer'),
    'GSM7295148': ('NH1', 'NonHealer'), 'GSM7295149': ('NH2', 'NonHealer'),
    'GSM8278603': ('NH4', 'NonHealer'),
}
grp = np.array([GSM2GRP.get(l, (l, 'Unknown'))[1] for l in lab])
name = np.array([GSM2GRP.get(l, (l, 'Unknown'))[0] for l in lab])
print('分组:', dict(pd.Series(grp).value_counts()))
print('样本:', dict(pd.Series(name).value_counts()))

# ---- 成纤维门控 ----
g2 = {g: i for i, g in enumerate(gene_ref)}
fc = [g2[g] for g in FIB if g in g2]
print(f'FIB marker 覆盖: {len(fc)}/{len(FIB)}')
sub = np.asarray(X[:, fc].todense())
fs = ((sub - sub.mean(0)) / (sub.std(0) + 1e-9)).mean(1)
is_fib = fs >= np.quantile(fs, .75)
print(f'成纤维细胞: {is_fib.sum():,} / {X.shape[0]:,}')

sel = np.where(is_fib)[0]
Xs = X[sel]
gm = np.asarray(Xs.mean(0)).ravel()
gs = np.sqrt(np.asarray(Xs.power(2).mean(0)).ravel() - gm ** 2) + 1e-9
Xz = (np.asarray(Xs.todense()) - gm) / gs
umi = np.asarray(Xs.sum(1)).ravel()
gr = grp[sel]; nm = name[sel]

SC = {k: Xz[:, [g2[g] for g in v if g in g2]].mean(1) for k, v in M.items()}
print('\nmarker 覆盖:')
for k, v in M.items():
    print(f'  {k:8s} {len([g for g in v if g in g2])}/{len(v)}')

# ---- 深度残差校正（复用 S11 方法，关键！）----
# GSE231643 各样本深度可能差异大，必须回归掉 log UMI 才能排除深度伪影
logu = np.log1p(umi)
logu_c = logu - logu.mean()
den = (logu_c ** 2).sum() + 1e-12
SC_res = {}
for k in M:
    yv = SC[k]
    beta = (logu_c * (yv - yv.mean())).sum() / den
    SC_res[k] = yv - beta * logu_c          # 残差分数

# ---- 细胞级分组均值（H1）----
print('\n' + '=' * 78)
print('H1 细胞级 Healer−NonHealer（原始 | 残差）')
print('=' * 78)
h1 = {}
for k in ['F1', 'F2', 'F3', 'F5', 'F6', 'F6i', 'F7', 'F7e', 'HEFibro']:
    raw_d = SC[k][gr == 'Healer'].mean() - SC[k][gr == 'NonHealer'].mean()
    res_d = SC_res[k][gr == 'Healer'].mean() - SC_res[k][gr == 'NonHealer'].mean()
    h1[k] = {'raw': float(raw_d), 'res': float(res_d)}
    print(f'  {k:8s} raw={raw_d:+.4f}  res={res_d:+.4f}')
print(f'  {"UMI":8s} Healer={umi[gr=="Healer"].mean():.1f}  NonHealer={umi[gr=="NonHealer"].mean():.1f}')

# ---- 样本级结果（本队列 n=8，样本即患者）----
print('\n' + '=' * 78)
print('样本级结果（GSE231643，8 样本）')
print('=' * 78)
rows = []
for s in np.unique(nm):
    m = nm == s
    if m.sum() < 30:
        continue
    r = {'sample': s, 'group': pd.Series(gr[m]).mode()[0],
         'n_cells': int(m.sum()), 'umi': float(umi[m].mean())}
    for k in M:
        r[k] = float(SC[k][m].mean())
        r[k + '_res'] = float(SC_res[k][m].mean())
    rows.append(r)
P = pd.DataFrame(rows).sort_values(['group', 'sample'])
print(P[[c for c in P.columns if not c.endswith('_res')]].round(4).to_string(index=False))

print('\n分组均值:')
print(P.groupby('group')[[c for c in P.columns if c in M]].mean().round(4).to_string())

# ---- 置换检验（原始 + 残差）----
print('\n' + '=' * 78)
print('置换检验：Healer vs NonHealer（n=5 vs 3）—— 原始 & 残差')
print('=' * 78)
rng = np.random.default_rng(31)
y = (P['group'].values == 'Healer').astype(int)
res = {'n_healer': int(y.sum()), 'n_nonhealer': int((1 - y).sum())}

def perm_p(v, y, nperm=5000, rng=None):
    obs = v[y == 1].mean() - v[y == 0].mean()
    cnt = 0
    for _ in range(nperm):
        yp = rng.permutation(y)
        if (v[yp == 1].mean() - v[yp == 0].mean()) >= obs:
            cnt += 1
    return obs, (cnt + 1) / (nperm + 1)

for k in ['F6', 'F6i', 'F7', 'F7e', 'HEFibro', 'F2', 'F3', 'F1', 'F5']:
    obs_r, p_r = perm_p(P[k].values, y, rng=rng)
    obs_e, p_e = perm_p(P[k + '_res'].values, y, rng=rng)
    tag = '✅' if p_e < 0.05 else ('⚠️' if p_e < 0.10 else '❌')
    print(f'  {tag} {k:8s} raw: {obs_r:+.4f} p={p_r:.4f} | res: {obs_e:+.4f} p={p_e:.4f}')
    res[k] = {'delta_raw': float(obs_r), 'p_raw': p_r,
              'delta_res': float(obs_e), 'p_res': p_e}

# ---- 细胞级置换检验（更大 n，更稳）----
print('\n' + '=' * 78)
print('细胞级置换检验（5000 次，Healer vs NonHealer 细胞标签置换）')
print('=' * 78)
yc = (gr == 'Healer').astype(int)
for k in ['F6', 'F7', 'F7e', 'HEFibro', 'F1', 'F5']:
    obs_t = SC_res[k][gr == 'Healer'].mean() - SC_res[k][gr == 'NonHealer'].mean()
    null = np.array([SC_res[k][rng.permutation(yc) == 1].mean() -
                     SC_res[k][rng.permutation(yc) == 0].mean() for _ in range(2000)])
    p = float(((null >= obs_t).sum() + 1) / 2001)
    tag = '✅' if p < 0.05 else '❌'
    print(f'  {tag} {k:8s} res Δ={obs_t:+.4f} cell-level perm_p={p:.4f}')
    res[k]['cell_perm_p'] = p

# ---- 与 GSE165816 方向对比 ----
print('\n' + '=' * 78)
print('跨队列方向一致性（与 S10/S11 对比）')
print('=' * 78)
GSE165816_DIR = {  # S10 结果
    'F6': +0.1537, 'F6i': +0.1612, 'F7': +0.2821,
    'F7e': +0.3055, 'F1': -0.0456,
}
print(f'  {"指标":8s} {"GSE165816":>12s} {"GSE231643":>12s} {"方向一致?":>12s}')
for k, v0 in GSE165816_DIR.items():
    v1 = res[k]['delta_res']
    same = '✅ 一致' if np.sign(v0) == np.sign(v1) else '❌ 相反'
    print(f'  {k:8s} {v0:>+12.4f} {v1:>+12.4f} {same:>12s}')

with open(OUT / 'S12_crosscohort_GSE231643.json', 'w', encoding='utf-8') as f:
    json.dump(res, f, indent=2, ensure_ascii=False)
P.to_csv(OUT / 'S12_GSE231643_samples.csv', index=False, encoding='utf-8-sig')
print('\n[saved] S12_crosscohort_GSE231643.json')
