#!/usr/bin/env python3
# 337c: HM3 summary statistics for the ADSP African American 70% training GWAS (same format/filters as 249c), c7 links and PRS-CS inputs (as 157).
import os, numpy as np, pandas as pd
R = '/path/to/project/'; A = R + 'prs/c7/'
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
S = pd.read_csv(R + 'data/anc/SETS_adspNHB_s70.tsv', sep='\t')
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
        d = d.merge(hm[['ID', 'chr', 'pos38', 'rsid']], on='ID'); nm = f'anc_{s.set}_{t}'
        f = R + f'prs/sst/{nm}.agesex.tsv'
        d[['ID', 'chr', 'pos38', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']].to_csv(f, sep='\t', index=False)
        c7 = f'adspNHB_{t}'
        if os.path.lexists(A + f'sst/{c7}.tsv'): os.remove(A + f'sst/{c7}.tsv')
        os.symlink(f, A + f'sst/{c7}.tsv')
        d.rename(columns={'rsid': 'SNP', 'a1': 'A1', 'a0': 'A2', 'beta': 'BETA', 'beta_se': 'SE'})[['SNP', 'A1', 'A2', 'BETA', 'SE']].to_csv(A + f'prscs_in/{c7}.txt', sep='\t', index=False)
        open(A + f'prscs_in/{c7}.n', 'w').write(str(int(round(d.n_eff.median()))))
        ap = d[(d.chr == 19) & d.pos38.between(44_400_000, 46_500_000)]
        print(c7, 'n_hm3', len(d), 'n_eff_median', float(d.n_eff.median()), 'n_gws', int((d.p < 5e-8).sum()), 'lead_apoe_p', float(ap.p.min()) if len(ap) else None, flush=True)
open(A + 'tasks/fit_aa.txt', 'w').write(''.join(f'adspNHB_{t} afr\n' for t in ['AD', 'MEM', 'EXF', 'LAN']))
open(A + 'tasks/prscs_aa.txt', 'w').write(''.join(f'adspNHB_{t} {c} afr\n' for t in ['AD', 'MEM', 'EXF', 'LAN'] for c in range(1, 23)))
print('DONE')
