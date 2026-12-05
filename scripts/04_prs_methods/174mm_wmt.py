#!/usr/bin/env python3
# 174mm (2026-11-22, v2): wMT-SBLUP for the association cohorts (MESA, MHAS, U19): same as 174 but on the PRS-CS scores in prs/c7/mm/prscs/; output prs/c7/mm/wmt/. Usage: 174mm_wmt.py SET MMSET
# 7-cohort chapter: wMT-SBLUP (Maier et al. 2018, SMTpred) on the single-trait PRS-CS scores of one multi-trait set in one test set;
# h2 / rg / N from our LDSC (results/c7/ldsc_<set>.tsv). Output prs/c7/wmt/wmt_<set>_<trait>__<test>.<ver>.tsv. Usage: 174_c7_wmt.py SET TEST
import sys, os, subprocess, itertools, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
st, te = sys.argv[1:3]; anc, PH, phf, lab = MT[st]; nms = [f'{st}_{"3MSE" if t == "MMSE3" else t}' for t in PH]
W = A + f'wmt_work/mm/{st}__{te}/'; O = A + 'mm/wmt/'; os.makedirs(W, exist_ok=True); os.makedirs(O, exist_ok=True)
PY = R + 'tools/py27/bin/python'; SM = R + 'tools/smtpred/smtpred.py'
L = pd.read_csv(R + f'results/c7/ldsc_{st}.tsv', sep='\t')
h2 = [max(float(L[(L.analysis == 'h2') & (L.trait1 == n)].estimate.iloc[0]), 0.01) for n in nms]
N = [float(L[(L.analysis == 'h2') & (L.trait1 == n)].N.iloc[0]) for n in nms]
rg = []
for i, j in itertools.combinations(range(len(nms)), 2):
    x = L[(L.analysis == 'rg') & (L.trait1 == nms[i]) & (L.trait2 == nms[j])].estimate.iloc[0]; rg.append(float(np.clip(x, -0.99, 0.99)))
for ver in ['all', 'noAPOE']:
    d = W + ver + '/'; os.makedirs(d, exist_ok=True); files = []
    for n in nms:
        p = pd.read_csv(A + f'mm/prscs/{n}__{te}.{ver}.tsv', sep='\t', dtype={'IID': str})
        prof = pd.DataFrame({'FID': p.IID, 'IID': p.IID, 'PHENO': -9, 'CNT': 1, 'CNT2': 1, 'SCORE': p.SCORE})
        f = d + f'{n}.profile'; open(f, 'w').write(' ' + prof.to_string(index=False) + chr(10)); files.append(f)
    cmd = [PY, SM, '--h2', *map(str, h2), '--rg', *map(str, rg), '--n', *map(str, N), '--scorefiles', *files, '--blup', '--alltraits', '--out', d]
    r = subprocess.run(cmd, capture_output=True, text=True); open(d + 'run.log', 'w').write(r.stdout + r.stderr)
    if r.returncode: raise RuntimeError(r.stdout[-2000:] + r.stderr[-2000:])
    sc = pd.read_csv(d + 'multi_trait.score', sep=r'\s+', dtype={'IID': str}); cols = [c for c in sc.columns if c not in ('FID', 'IID')]
    for k, n in enumerate(nms):
        c = [c for c in cols if n in c] or [cols[k]]
        sc[['IID', c[0]]].rename(columns={c[0]: 'SCORE'}).to_csv(O + f'wmt_{n}__{te}.{ver}.tsv', sep='\t', index=False)
print('DONE', st, te, 'h2', np.round(h2, 3), 'rg', np.round(rg, 2))
