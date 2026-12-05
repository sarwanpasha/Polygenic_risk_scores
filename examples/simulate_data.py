#!/usr/bin/env python3
"""Simulate a small dummy dataset for the minimum working examples.

Creates, in OUT (default: dummy/), 22 chromosomes with variants in LD blocks:
  geno.{bed,bim,fam}       genotypes of all simulated participants (PLINK 1 binary)
  ref.{bed,bim,fam}        an independent LD reference panel (same LD structure)
  pheno.tsv                IID, AD (0/1), MEM, EXF, LAN (z-scores), Age, Sex, APOE4 (0/1/2), PC1..PC4
  train.ids / test.ids     70/30 split stratified by AD status (one IID per line)
  blocks.txt               LD blocks (chr, start, stop) used to simulate LD
  sumstats_<TRAIT>.tsv     GWAS summary statistics in the training participants
                           (SNP CHR BP A1 A2 FREQ BETA SE Z P N [N_CASE N_CONTROL])

Only numpy, scipy and pandas are needed. The data are synthetic and contain no real person.
"""
import argparse, os
import numpy as np, pandas as pd
from scipy import stats

p = argparse.ArgumentParser()
p.add_argument('--out', default='dummy'); p.add_argument('--n', type=int, default=3000)
p.add_argument('--n-ref', type=int, default=1000); p.add_argument('--m', type=int, default=4400)
p.add_argument('--block', type=int, default=50); p.add_argument('--seed', type=int, default=1)
a = p.parse_args()
rng = np.random.default_rng(a.seed); os.makedirs(a.out, exist_ok=True)

B = a.block; M = a.m - a.m % (22 * B)                     # 22 chromosomes, each a whole number of LD blocks
nb = M // B
chrom = np.repeat(np.arange(1, 23), M // 22)
bp = np.tile(np.arange(1, M // 22 + 1) * 20000 + 10000, 22)   # 20 kb apart (similar to HapMap3 density)
freq = rng.uniform(0.05, 0.5, M)
snp = np.array([f'rs{100000 + j}' for j in range(M)])
a1, a2 = np.array(['A'] * M), np.array(['G'] * M)
rho = 0.7
L = np.linalg.cholesky(rho ** np.abs(np.subtract.outer(np.arange(B), np.arange(B))))
thr = stats.norm.ppf(freq)

def genotypes(n):
    G = np.empty((n, M), dtype=np.int8)
    for b in range(nb):
        s = slice(b * B, (b + 1) * B)
        h1 = (rng.standard_normal((n, B)) @ L.T) < thr[s]
        h2 = (rng.standard_normal((n, B)) @ L.T) < thr[s]
        G[:, s] = h1.astype(np.int8) + h2.astype(np.int8)
    return G                      # count of allele A1

def write_bed(prefix, G, ids):
    n = G.shape[0]
    code = np.array([3, 2, 0], dtype=np.uint8)          # A1 count 0 -> 11, 1 -> 10, 2 -> 00
    pad = (-n) % 4
    with open(prefix + '.bed', 'wb') as f:
        f.write(bytes([0x6c, 0x1b, 0x01]))
        for j in range(M):
            c = np.concatenate([code[G[:, j]], np.zeros(pad, np.uint8)]).reshape(-1, 4)
            f.write((c[:, 0] | (c[:, 1] << 2) | (c[:, 2] << 4) | (c[:, 3] << 6)).astype(np.uint8).tobytes())
    pd.DataFrame({'c': chrom, 's': snp, 'g': 0, 'b': bp, 'a1': a1, 'a2': a2}).to_csv(prefix + '.bim', sep='\t', header=False, index=False)
    pd.DataFrame({'f': ids, 'i': ids, 'p': 0, 'm': 0, 'x': 0, 'y': -9}).to_csv(prefix + '.fam', sep=' ', header=False, index=False)

G = genotypes(a.n); R = genotypes(a.n_ref)
ids = np.array([f'ID{i:05d}' for i in range(a.n)])
write_bed(os.path.join(a.out, 'geno'), G, ids)
write_bed(os.path.join(a.out, 'ref'), R, np.array([f'REF{i:05d}' for i in range(a.n_ref)]))
pd.DataFrame({'chr': [chrom[b * B] for b in range(nb)], 'start': [bp[b * B] for b in range(nb)],
              'stop': [bp[(b + 1) * B - 1] + 1 for b in range(nb)]}).to_csv(os.path.join(a.out, 'blocks.txt'), sep='\t', index=False)

# genetic effects: an "APOE-like" large-effect variant plus polygenic effects shared (negatively) with cognition
X = (G - 2 * freq) / np.sqrt(2 * freq * (1 - freq))
causal = rng.choice(M, 200, replace=False)
b_ad = np.zeros(M); b_ad[causal] = rng.normal(0, 1, 200)
apoe = int(np.where(chrom == 19)[0][25]); b_ad[apoe] = 0     # "APOE-like" variant on chromosome 19
def scale(g, h2): return g / g.std() * np.sqrt(h2)
g_ad = scale(X @ b_ad, 0.15) + 0.9 * X[:, apoe] / X[:, apoe].std() * np.sqrt(0.08)
liab = g_ad + rng.normal(0, np.sqrt(1 - g_ad.var()), a.n)
AD = (liab > np.quantile(liab, 0.7)).astype(int)
ph = pd.DataFrame({'IID': ids, 'AD': AD})
for t, r in [('MEM', -0.6), ('EXF', -0.4), ('LAN', -0.4)]:
    b_t = r * b_ad + np.sqrt(1 - r ** 2) * np.where(np.isin(np.arange(M), causal), rng.normal(0, 1, M), 0)
    g_t = scale(X @ b_t, 0.2) - 0.3 * X[:, apoe] / X[:, apoe].std() * np.sqrt(0.02)
    y = g_t + rng.normal(0, 1, a.n) - 0.4 * AD
    ph[t] = (y - y.mean()) / y.std()
ph['Age'] = np.round(rng.normal(76, 7, a.n) + 2 * AD, 1); ph['Sex'] = rng.integers(0, 2, a.n)
ph['APOE4'] = G[:, apoe]
U, S, _ = np.linalg.svd(X[:, ::4] - X[:, ::4].mean(0), full_matrices=False)
for k in range(4): ph[f'PC{k + 1}'] = U[:, k] * S[k] / np.sqrt(a.n)
ph.to_csv(os.path.join(a.out, 'pheno.tsv'), sep='\t', index=False)
tr = np.zeros(a.n, bool)
for v in (0, 1):
    w = np.where(AD == v)[0]; tr[rng.choice(w, int(round(0.7 * len(w))), replace=False)] = True
pd.Series(ids[tr]).to_csv(os.path.join(a.out, 'train.ids'), index=False, header=False)
pd.Series(ids[~tr]).to_csv(os.path.join(a.out, 'test.ids'), index=False, header=False)

# GWAS in the training participants (adjusting for Age, Sex and 4 PCs): linear for cognition, logistic (Newton) for AD
C = np.column_stack([np.ones(tr.sum()), ph.loc[tr, ['Age', 'Sex', 'PC1', 'PC2', 'PC3', 'PC4']].to_numpy()])
Gt = G[tr].astype(float); f_tr = Gt.mean(0) / 2
def linear(y):
    Q, _ = np.linalg.qr(C); yr = y - Q @ (Q.T @ y); Xr = Gt - Q @ (Q.T @ Gt)
    b = (Xr * yr[:, None]).sum(0) / (Xr ** 2).sum(0)
    res = yr[:, None] - Xr * b; df = len(y) - C.shape[1] - 1
    se = np.sqrt((res ** 2).sum(0) / df / (Xr ** 2).sum(0)); return b, se
def logistic(y):
    b = np.zeros(M); se = np.zeros(M)
    for j in range(M):
        Z = np.column_stack([C, Gt[:, j]]); w = np.zeros(Z.shape[1])
        for _ in range(25):
            pr = 1 / (1 + np.exp(-Z @ w)); H = Z.T @ (Z * (pr * (1 - pr))[:, None])
            step = np.linalg.solve(H, Z.T @ (y - pr)); w += step
            if np.abs(step).max() < 1e-8: break
        b[j] = w[-1]; se[j] = np.sqrt(np.linalg.inv(H)[-1, -1])
    return b, se
for t in ['AD', 'MEM', 'EXF', 'LAN']:
    y = ph.loc[tr, t].to_numpy(float)
    b, se = logistic(y) if t == 'AD' else linear(y)
    z = b / se
    d = pd.DataFrame({'SNP': snp, 'CHR': chrom, 'BP': bp, 'A1': a1, 'A2': a2, 'FREQ': f_tr.round(4), 'BETA': b, 'SE': se, 'Z': z,
                      'P': 2 * stats.norm.sf(np.abs(z)), 'N': int(tr.sum())})
    if t == 'AD': d['N_CASE'] = int(y.sum()); d['N_CONTROL'] = int(len(y) - y.sum())
    d.to_csv(os.path.join(a.out, f'sumstats_{t}.tsv'), sep='\t', index=False, float_format='%.6g')
print(f'wrote {a.out}: N = {a.n} ({AD.sum()} AD cases), M = {M} SNPs, train {tr.sum()}, test {(~tr).sum()}, reference panel {a.n_ref}')
