#!/usr/bin/env python3
# 327 (2026-11-22, v2): collect 323 outputs into one table (pairs + per-score OR), BH q within each figure x outcome, and write a compact
# pipe-delimited copy for plotting. Output results/v2/v2_pairs_all.tsv and tmp/compact/v2_c.txt
import pandas as pd, glob, os, numpy as np
from statsmodels.stats.multitest import multipletests
R = '/path/to/project/'
P = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(R + 'results/v2/auc/*.pairs.tsv') if os.path.getsize(f) > 5], ignore_index=True)
S = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(R + 'results/v2/auc/*.single.tsv') if os.path.getsize(f) > 5], ignore_index=True)
k = ['test', 'outcome', 'method', 'score']
S1 = S[k + ['OR', 'OR_lo', 'OR_hi', 'p_OR']]
P = P.merge(S1.rename(columns={'score': 'first', 'OR': 'OR1', 'OR_lo': 'OR1_lo', 'OR_hi': 'OR1_hi', 'p_OR': 'p_OR1'}), on=['test', 'outcome', 'method', 'first'], how='left')
P = P.merge(S1.rename(columns={'score': 'second', 'OR': 'OR2', 'OR_lo': 'OR2_lo', 'OR_hi': 'OR2_hi', 'p_OR': 'p_OR2'}), on=['test', 'outcome', 'method', 'second'], how='left')
P['grp'] = np.where(P.fig == 'int_ad_cog', 'int', P.fig)
P['q'] = np.nan
for g, i in P.groupby(['grp', 'outcome']).groups.items():
    P.loc[i, 'q'] = multipletests(P.loc[i, 'p'], method='fdr_bh')[1]
P.to_csv(R + 'results/v2/v2_pairs_all.tsv', sep='\t', index=False)
os.makedirs(R + 'tmp/compact', exist_ok=True)
F = {'int_ad_cog': 0, 'ext_uffAD_ukb': 1, 'ext_bl26AD_ukb': 2}
c = pd.DataFrame({'f': P.fig.map(F), 't': P.test, 'o': P.outcome, 'm': P.method, 'l': P.second, 'N': P.N, 'n': P.cases})
for a, b in [('A1', 'AUC1'), ('A2', 'AUC2'), ('d', 'delta'), ('lo', 'lo'), ('hi', 'hi'), ('O1', 'OR1'), ('O1l', 'OR1_lo'), ('O1h', 'OR1_hi'), ('O2', 'OR2'), ('O2l', 'OR2_lo'), ('O2h', 'OR2_hi')]:
    c[a] = P[b].round(3)
for a, b in [('p', 'p'), ('q', 'q'), ('pO1', 'p_OR1'), ('pO2', 'p_OR2')]:
    c[a] = P[b].map(lambda v: f'{v:.2g}')
c.to_csv(R + 'tmp/compact/v2_c.txt', sep='|', index=False)
print(P.shape, P.groupby(['fig', 'outcome']).size().to_dict())
