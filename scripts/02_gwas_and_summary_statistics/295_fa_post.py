#!/usr/bin/env python3
# 295: full-ADSP (Set A + Set B) training GWAS helpers. Modes:
# covar SET   PCA eigenvec (data/fa/SET.pca.eigenvec) + data/fa/SET.agesex -> data/fa/SET.covar (Age, Female, PC1-10)
# sst G       GWAS gwas/fa/G_{ad,cog}_chr*.glm.* -> prs/c7/sst/faG_{AD,MEM,EXF,LAN}.tsv (HM3, same format and filters as 282 / 157_c7_sst.py;
#             n_eff = 4 / (1/cases + 1/controls) for AD, OBS_CT for cognition). Asian: AD only (cognition N = 573 < 1,000).
import sys, os, numpy as np, pandas as pd
R = '/path/to/project/'; D = R + 'data/fa/'; G = R + 'gwas/fa/'; S = R + 'prs/c7/sst/'
mode, arg = sys.argv[1], sys.argv[2]
if mode == 'covar':
    pc = pd.read_csv(D + arg + '.pca.eigenvec', sep='\t', dtype=str).rename(columns={'#FID': 'FID', '#IID': 'IID'})
    if 'FID' not in pc: pc['FID'] = pc.IID
    ag = pd.read_csv(D + arg + '.agesex', sep='\t', dtype=str); x = pc.merge(ag[['IID', 'Age', 'Female']], on='IID')
    assert len(x) == len(pc) == len(ag), (arg, len(x), len(pc), len(ag))
    x[['FID', 'IID', 'Age', 'Female'] + [f'PC{i}' for i in range(1, 11)]].rename(columns={'FID': '#FID'}).to_csv(D + arg + '.covar', sep='\t', index=False); print('COVAR', arg, len(x))
elif mode == 'sst':
    g = arg; hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
    ph = pd.read_csv(D + f'fa{g}_ad.pheno', sep='\t'); nca = int((ph.AD == 2).sum()); nco = int((ph.AD == 1).sum()); neff = 4 / (1 / nca + 1 / nco)
    jobs = [(f'fa{g}_AD', 'ad', 'AD.glm.logistic.hybrid')] + ([] if g == 'Asian' else [(f'fa{g}_{t}', 'cog', f'{t}.glm.linear') for t in ['MEM', 'EXF', 'LAN']])
    for nm, pre, suf in jobs:
        L = []
        for c in range(1, 23):
            d = pd.read_csv(G + f'{g}_{pre}_chr{c}.{suf}', sep='\t'); d = d[d.ERRCODE == '.']
            if 'OR' in d: d['BETA'] = np.log(d.OR); d['SE'] = d['LOG(OR)_SE']
            d['a1'] = d.A1; d['a0'] = np.where(d.A1 == d.ALT, d.REF, d.ALT)
            d = d.rename(columns={'BETA': 'beta', 'SE': 'beta_se', 'P': 'p'}); d['n_eff'] = neff if pre == 'ad' else d.OBS_CT
            L.append(d[['ID', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']])
        d = pd.concat(L); d = d[np.isfinite(d.beta) & (d.beta_se > 0)].drop_duplicates('ID', keep=False).merge(hm[['ID', 'chr', 'pos38']], on='ID')
        assert not os.path.exists(S + nm + '.tsv') or nm.startswith('fa'), nm
        d[['ID', 'chr', 'pos38', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']].to_csv(S + nm + '.tsv', sep='\t', index=False)
        print('SST', nm, 'variants', len(d), 'n_eff median', round(float(d.n_eff.median()), 1), 'min p', d.p.min(), 'n_sig_5e8', int((d.p < 5e-8).sum()), flush=True)
    print(g, 'cases', nca, 'controls', nco, 'neff', round(neff, 1))
