#!/usr/bin/env python3
# 317: multi-trait tools rerun with AD as a fourth trait (AD + memory + executive + language), so that every
# multi-trait tool gives its own AD-target score (like-for-like with its cognition scores). Two sets, NHW:
#   faNHWadcog   = full ADSP NHW AD GWAS (faNHW_AD) + full ADSP NHW cognition GWAS (faNHW_MEM/EXF/LAN); tests FHS, WHI, ADNI
#   adspNHWadcog = ADSP Set A AD GWAS (adspNHW_AD) + ADSP Set A cognition GWAS (adspNHW_MEM/EXF/LAN); test ADSP Set B
# The GWAS are the existing ones (aliases by symlink, nothing refitted). This script makes: combined phenotype files (AD 1/2 + cognition;
# in Set A the AD and cognition samples are disjoint, so their phenotypic correlation is undefined and set to 0 by 172b/173b),
# symlinks sst/, sst_matched/, mtag/in/ (cognition), prscs/ scores (for wMT-SBLUP), the MTAG input of AD (allele frequency of the AD
# training set, as 157 does for quantitative traits), and appends the two sets to prs/c7/mt_sets.tsv (backup tmp/bak_317/).
import sys, os, shutil, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
P2 = 'plink2'
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-2000:] + r.stderr[-2000:])
def link(src, dst):
    if not os.path.exists(src): raise FileNotFoundError(src)
    if os.path.lexists(dst): os.remove(dst)
    os.symlink(src, dst)
SETS = {'faNHWadcog': ('faNHW', R + 'data/fa/faNHW_ad.pheno', R + 'data/fa/faNHW_cog.pheno', R + 'data/fa/faNHW_ad.keep', ['fhsNHW', 'whiNHW', 'adniNHW']),
        'adspNHWadcog': ('adspNHW', R + 'data/anc/adspNHW_ad_disj.pheno', R + 'data/anc/adspNHW_cog_disj.pheno', R + 'data/anc/adspNHW_ad_disj.keep', ['adspNHW'])}
os.makedirs(R + 'data/mtad', exist_ok=True); os.makedirs(R + 'tmp/bak_317', exist_ok=True)
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
for st, (b, adp, cgp, adk, tests) in SETS.items():
    a = pd.read_csv(adp, sep=r'\s+', dtype=str); c = pd.read_csv(cgp, sep=r'\s+', dtype=str)
    m = a[['FID', 'IID', 'AD']].merge(c[['FID', 'IID', 'MEM', 'EXF', 'LAN']], on=['FID', 'IID'], how='outer')
    m.to_csv(R + f'data/mtad/{st}.pheno', sep='\t', index=False, na_rep='NA')
    print(st, 'pheno', len(m), 'AD', m.AD.notna().sum(), 'cog', m.MEM.notna().sum(), 'both', (m.AD.notna() & m.MEM.notna()).sum(), flush=True)
    for t in ['AD', 'MEM', 'EXF', 'LAN']:
        link(A + f'sst/{b}_{t}.tsv', A + f'sst/{st}_{t}.tsv')
        link(A + f'sst_matched/{b}_{t}_eur_qc.tsv', A + f'sst_matched/{st}_{t}_eur_qc.tsv')
        for te in tests:
            for ver in ['all', 'noAPOE']: link(A + f'prscs/{b}_{t}__{te}.{ver}.tsv', A + f'prscs/{st}_{t}__{te}.{ver}.tsv')
        if t != 'AD': link(A + f'mtag/in/{b}_{t}.txt', A + f'mtag/in/{st}_{t}.txt')
    o = A + f'freq/{os.path.basename(adk)}'
    if not os.path.exists(o + '.afreq'):
        L = []
        for ch in range(1, 23):
            run(f'{P2} --pfile {R}geno/adsp/chr{ch} --keep {adk} --extract {R}ref/hm3_common.ids --freq --threads 8 --memory 50000 --out {o}_chr{ch}')
            L.append(pd.read_csv(f'{o}_chr{ch}.afreq', sep='\t'))
        pd.concat(L).to_csv(o + '.afreq', sep='\t', index=False)
    fq = pd.read_csv(o + '.afreq', sep='\t')[['ID', 'ALT', 'ALT_FREQS']]
    d = pd.read_csv(A + f'sst/{b}_AD.tsv', sep='\t', dtype={'ID': str}).merge(hm[['ID', 'rsid']], on='ID').merge(fq, on='ID')
    d['freq'] = np.where(d.a1 == d.ALT, d.ALT_FREQS, 1 - d.ALT_FREQS)
    pd.DataFrame({'snpid': d.rsid, 'chr': d.chr, 'bpos': d.pos38, 'a1': d.a1, 'a2': d.a0, 'z': d.beta / d.beta_se, 'n': d.n_eff, 'freq': d.freq,
                  'pval': d.p}).to_csv(A + f'mtag/in/{st}_AD.txt', sep='\t', index=False)
    print(st, 'mtag AD input', len(d), flush=True)
f = A + 'mt_sets.tsv'; shutil.copy(f, R + 'tmp/bak_317/mt_sets.tsv')
ms = pd.read_csv(f, sep='\t'); ms = ms[~ms.set.isin(list(SETS))]
for st in SETS: ms.loc[len(ms)] = [st, 'eur', R + f'data/mtad/{st}.pheno', 'AD,MEM,EXF,LAN', ','.join(f'{st}_{t}' for t in ['AD', 'MEM', 'EXF', 'LAN'])]
ms.to_csv(f, sep='\t', index=False); print('PREP DONE')
