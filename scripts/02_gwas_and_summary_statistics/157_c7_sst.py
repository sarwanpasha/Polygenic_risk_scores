#!/usr/bin/env python3
# 7-cohort chapter: GWAS output -> harmonised HM3 summary statistics prs/c7/sst/<name>.tsv (same format/filters as 95d_anc_sst.py),
# PRS-CS inputs (prs/c7/prscs_in) and MTAG inputs (prs/c7/mtag/in, allele frequency of the training set). Existing ADSP / external
# summary statistics are linked (read only). Usage: 157_c7_sst.py
import sys, os, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
P2 = 'plink2'
for d in ['sst', 'prscs_in', 'mtag/in', 'freq']: os.makedirs(A + d, exist_ok=True)
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-2000:] + r.stderr[-2000:])
def gwas2sst(prefix, suffix, nm, neff_ad=None):
    L = []
    for c in range(1, 23):
        f = f'{prefix}_chr{c}.{suffix}'
        if not os.path.exists(f): print('missing', f); return None
        d = pd.read_csv(f, sep='\t'); d = d[d.ERRCODE == '.']
        if 'OR' in d: d['BETA'] = np.log(d.OR); d['SE'] = d['LOG(OR)_SE']
        d['a1'] = d.A1; d['a0'] = np.where(d.A1 == d.ALT, d.REF, d.ALT)
        d = d.rename(columns={'BETA': 'beta', 'SE': 'beta_se', 'P': 'p'}); d['n_eff'] = neff_ad if neff_ad else d.OBS_CT
        L.append(d[['ID', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']])
    d = pd.concat(L); d = d[np.isfinite(d.beta) & (d.beta_se > 0)].drop_duplicates('ID', keep=False)
    d = d.merge(hm[['ID', 'chr', 'pos38']], on='ID')
    d[['ID', 'chr', 'pos38', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']].to_csv(A + f'sst/{nm}.tsv', sep='\t', index=False)
    return d
rows = []
# new cohorts
for st, (co, pre, traits) in GWAS.items():
    for t in traits:
        nm = f'{pre}_{gwas_trait_name(t)}'
        if t == 'AD':  # binary (ADNI): logistic (Firth fallback); n_eff = 4 / (1/cases + 1/controls) of the GWAS sample
            ph = pd.read_csv(C + f'train/{st}.pheno', sep='\t'); nca = int((ph.AD == 2).sum()); nco = int((ph.AD == 1).sum())
            d = gwas2sst(C + f'gwas/{st}', 'AD.glm.logistic.hybrid', nm, neff_ad=4 / (1 / nca + 1 / nco))
        else: d = gwas2sst(C + f'gwas/{st}', f'{t}.glm.linear', nm)
        if d is not None: rows.append(dict(name=nm, n_hm3=len(d), n_eff_median=float(d.n_eff.median()), min_p=d.p.min(), n_gws=int((d.p < 5e-8).sum()))); print(rows[-1], flush=True)
# (ADSP NHB is test only: Set A cognition 909 < 1,000 people; no NHB AD-GWAS people outside Set B)
# links to existing
for n, s in SST.items():
    f = A + f'sst/{n}.tsv'
    if not os.path.exists(f) and s['src'] != f and os.path.exists(s['src']): os.symlink(s['src'], f)
# PRS-CS / MTAG inputs for every available SST
fq_cache = {}
def freq(n):
    s = SST[n]; k = s['keep']
    if k is None: return None
    key = k
    if key in fq_cache: return fq_cache[key]
    o = A + f'freq/{os.path.basename(k)}'
    if not os.path.exists(o + '.afreq'):
        if s['cohort'] == 'ADSP':
            L = []
            for c in range(1, 23):
                run(f'{P2} --pfile {R}geno/adsp/chr{c} --keep {k} --extract {R}ref/hm3_common.ids --freq --threads 16 --memory 100000 --out {o}_chr{c}')
                L.append(pd.read_csv(f'{o}_chr{c}.afreq', sep='\t'))
            pd.concat(L).to_csv(o + '.afreq', sep='\t', index=False)
        else:
            co = {'FHS': 'fhs', 'MESA': 'mesa', 'WHI': 'whi', 'HCHS/SOL': 'hchs', 'ADNI': 'adni'}[s['cohort']]
            run(f'{P2} --bfile {C}geno/{co}/all --keep {k} --freq --threads 16 --memory 100000 --out {o}')
    f = pd.read_csv(o + '.afreq', sep='\t')[['ID', 'ALT', 'ALT_FREQS']]; fq_cache[key] = f; return f
for n in SST:
    if not exists_sst(n): continue
    d = pd.read_csv(A + f'sst/{n}.tsv', sep='\t', dtype={'ID': str}).merge(hm[['ID', 'rsid']], on='ID')
    d.rename(columns={'rsid': 'SNP', 'a1': 'A1', 'a0': 'A2', 'beta': 'BETA', 'beta_se': 'SE'})[['SNP', 'A1', 'A2', 'BETA', 'SE']].to_csv(A + f'prscs_in/{n}.txt', sep='\t', index=False)
    open(A + f'prscs_in/{n}.n', 'w').write(str(int(round(d.n_eff.median()))))
    if not SST[n]['binary']:
        fq = freq(n); m = d.merge(fq, on='ID'); m['freq'] = np.where(m.a1 == m.ALT, m.ALT_FREQS, 1 - m.ALT_FREQS)
        pd.DataFrame({'snpid': m.rsid, 'chr': m.chr, 'bpos': m.pos38, 'a1': m.a1, 'a2': m.a0, 'z': m.beta / m.beta_se, 'n': m.n_eff, 'freq': m.freq,
                      'pval': m.p}).to_csv(A + f'mtag/in/{n}.txt', sep='\t', index=False)
    print('inputs', n, len(d), flush=True)
pd.DataFrame(rows).to_csv(A + 'sst/SUMMARY_new.tsv', sep='\t', index=False); print('DONE')
