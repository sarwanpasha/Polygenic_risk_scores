#!/usr/bin/env python3
# 320 (2026-11-19, request): MESA / MHAS / U19 sets. For each PRS (whole genome and APOE region removed), people in the top vs bottom
# PRS quartile x APOE e4 carrier (>= 1 e4) vs non-carrier: 2x2 table, Pearson chi-square (no continuity correction; Yates-corrected p and
# Fisher exact p also given). Same people, PRS processing (residualised on 10 within-set PCs, standardised) and quartiles as 301 section A.
# 320_v2 (2026-11-22): same analysis for the six v2 tools; fixed model per grid tool from results/v2/mm_choice.tsv (via 301_mm_assoc_v2).
# Usage: 320_mm_quartile_chisq_v2.py METHODS (comma list). Output results/mm/mm_quartile_chisq_v2.tsv
import sys
src = open('/path/to/project/scripts/301_mm_assoc_v2.py').read()
exec(src.split('AP, TR, IN, CM, CO, NN = [], [], [], [], [], []')[0])
from scipy.stats import chi2_contingency, fisher_exact
ROWS = []
for M in METHODS:
    for s, g in SETS.items():
        if not os.path.exists(C + f'mm/{s}.tsv'): continue
        d0 = pd.read_csv(C + f'mm/{s}.tsv', sep='\t', dtype={'IID': str})
        pc = pd.read_csv(C + f'mm/{s}.pca.eigenvec', sep='\t', dtype=str).rename(columns={'#IID': 'IID', '#FID': 'FID'})[['IID'] + PCS]; pc[PCS] = pc[PCS].astype(float)
        d0 = d0.merge(pc, on='IID')
        for lab, w in prs_list(g, M):
            for ver in ['all', 'noAPOE']:
                f = A + f'mm/{M}/{w}__{s}.{ver}.tsv'
                if not os.path.exists(f): continue
                x = pd.read_csv(f, sep='\t', dtype={'IID': str}); col = pick(M, w, g, [c for c in x.columns[1:] if x[c].notna().any() and x[c].std() > 0])  # v2
                if col is None: continue
                if M == 'lassosum2' and x.shape[1] > 2: continue
                x = x[['IID', col]].rename(columns={col: 'PRS'}); dd = d0[['IID', 'APOE4'] + PCS].merge(x, on='IID').dropna(subset=['PRS', 'APOE4'])
                r_ = dd.PRS - sm.OLS(dd.PRS, sm.add_constant(dd[PCS])).fit().fittedvalues; dd['Z'] = z(r_).values
                q = pd.qcut(dd.Z, 4, labels=False); hi, lo = dd[q == 3], dd[q == 0]
                tab = [[int((hi.APOE4 > 0).sum()), int((hi.APOE4 == 0).sum())], [int((lo.APOE4 > 0).sum()), int((lo.APOE4 == 0).sum())]]
                c2, p, _, _ = chi2_contingency(tab, correction=False); c2y, py, _, _ = chi2_contingency(tab, correction=True); orf, pf = fisher_exact(tab)
                ROWS.append(dict(method=M, set=SLAB[s], prs=lab, version=ver, N=len(dd), top_e4=tab[0][0], top_non=tab[0][1], bottom_e4=tab[1][0], bottom_non=tab[1][1],
                                 top_pct=100 * tab[0][0] / sum(tab[0]), bottom_pct=100 * tab[1][0] / sum(tab[1]), chi2=c2, p_chi2=p, p_chi2_yates=py, OR=orf, p_fisher=pf))
out = pd.DataFrame(ROWS); out.to_csv(O + 'mm_quartile_chisq_v2.tsv', sep='\t', index=False, float_format='%.6g'); print('rows', len(out)); print(out.groupby(['method', 'set']).size().to_string())
