#!/usr/bin/env python3
"""Minimal LD score regression (Bulik-Sullivan et al. 2015) for the examples: SNP heritability of each trait and
genetic correlation of each pair, regressing chi-square (or z1*z2) on LD scores with a free intercept.
Writes a TSV with columns analysis (h2 | rg), trait1, trait2, estimate, N. Use the LDSC software for real analyses.

Example: python ldsc_lite.py --dir dummy --ldscores dummy/ldscores --traits AD MEM EXF LAN --out dummy/ldsc.tsv
"""
import argparse, glob, os
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument('--dir', default='dummy'); ap.add_argument('--ldscores', default='dummy/ldscores')
ap.add_argument('--traits', nargs='+', default=['AD', 'MEM', 'EXF', 'LAN']); ap.add_argument('--out', default='dummy/ldsc.tsv')
a = ap.parse_args()
L = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(os.path.join(a.ldscores, '*.l2.ldscore.gz')))])
M = len(L)
S = {}
for t in a.traits:
    s = pd.read_csv(os.path.join(a.dir, f'sumstats_{t}.tsv'), sep='\t')
    n = (4 / (1 / s.N_CASE + 1 / s.N_CONTROL)) if 'N_CASE' in s else s.N
    d = s[['SNP']].assign(Z=s.Z, N=n).merge(L[['SNP', 'L2']], on='SNP')
    S[t] = d[d.Z ** 2 <= np.maximum(80, 0.001 * d.N)]          # remove very large chi-square values, as LDSC does
def slope(y, l2, n):
    X = np.column_stack([np.ones(len(l2)), l2 * n / M]); w = 1 / np.maximum(l2, 1) ** 2
    b = np.linalg.lstsq(X * np.sqrt(w)[:, None], y * np.sqrt(w), rcond=None)[0]; return b[1]
rows, h2 = [], {}
for t, s in S.items():
    h2[t] = slope(s.Z ** 2, s.L2.values, s.N.values); rows.append(dict(analysis='h2', trait1=t, trait2='', estimate=h2[t], N=float(s.N.median())))
ts = list(S)
for i in range(len(ts)):
    for j in range(i + 1, len(ts)):
        m = S[ts[i]].merge(S[ts[j]], on=['SNP', 'L2'], suffixes=('1', '2'))
        gcov = slope(m.Z1 * m.Z2, m.L2.values, np.sqrt(m.N1 * m.N2).values)
        rg = gcov / np.sqrt(max(h2[ts[i]], 1e-4) * max(h2[ts[j]], 1e-4))
        rows.append(dict(analysis='rg', trait1=ts[i], trait2=ts[j], estimate=float(np.clip(rg, -0.99, 0.99)), N=np.nan))
pd.DataFrame(rows).to_csv(a.out, sep='\t', index=False); print(pd.DataFrame(rows).round(3).to_string(index=False))
