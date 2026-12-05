#!/usr/bin/env python3
# 241a: copy of 95d_anc_sst.py for the ADSP Whites age + sex GWAS (gwas/anc_agesex -> prs/sst/anc_<set>_<trait>.agesex.tsv)
# Ancestry-matched PRSice-2, step 4: GWAS output -> harmonised HM3 summary statistics prs/sst/anc_<set>_<trait>.tsv
# (same format and filters as 34_prep_sst.py; AD effective N from the training-set case/control counts)
import pandas as pd, numpy as np
R = '/path/to/project/'
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
S = pd.read_csv(R + 'data/anc/SETS.tsv', sep='\t')
S = S[S.set.str.startswith('adspNHW')].reset_index(drop=True)  # Whites only (age + sex re-run)
rows = []
for _, s in S.iterrows():
    traits = [('AD', 'AD.glm.logistic.hybrid')] if '_ad_' in s.set else [(t, f'{t}.glm.linear') for t in ['MEM', 'EXF', 'LAN']]
    for t, suf in traits:
        L = []
        for c in range(1, 23):
            d = pd.read_csv(R + f'gwas/anc_agesex/{s.set}_chr{c}.{suf}', sep='\t'); d = d[d.ERRCODE == '.']
            if 'OR' in d: d['BETA'] = np.log(d.OR); d['SE'] = d['LOG(OR)_SE']
            al = d.ID.str.split(':', expand=True); d['a1'] = d.A1; d['a0'] = np.where(d.A1 == al[2], al[3], al[2])
            d = d.rename(columns={'BETA': 'beta', 'SE': 'beta_se', 'P': 'p'})
            d['n_eff'] = 4 / (1 / s.cases + 1 / s.controls) if t == 'AD' else d.OBS_CT
            L.append(d[['ID', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']])
        d = pd.concat(L); d = d[np.isfinite(d.beta) & (d.beta_se > 0)].drop_duplicates('ID', keep=False)
        d = d.merge(hm[['ID', 'chr', 'pos38']], on='ID')
        nm = f'anc_{s.set}_{t}'
        d[['ID', 'chr', 'pos38', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']].to_csv(R + f'prs/sst/{nm}.agesex.tsv', sep='\t', index=False)
        rows.append(dict(name=nm, n_hm3=len(d), n_eff_median=float(d.n_eff.median()), min_p=d.p.min(), n_gws=int((d.p < 5e-8).sum())))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(R + 'data/anc/SST_SUMMARY_agesex.tsv', sep='\t', index=False)
print('DONE')
