#!/usr/bin/env python3
# 7-cohort chapter: MTAG for one multi-trait set (cognitive traits of one training cohort x ancestry), then MTAG summary statistics
# -> prs/c7/sst/mtag_<set>_<trait>.tsv and PRS-CS inputs (GWAS-equivalent N from the MTAG log). Usage: 171_c7_mtag.py SET
import sys, os, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
st = sys.argv[1]; anc, TR, phf, lab = MT[st]; I = A + 'mtag/in/'; O = A + 'mtag/out/'; os.makedirs(O, exist_ok=True)
nm = [f'{st}_{"3MSE" if t == "MMSE3" else t}' for t in TR]
c = (f'{R}tools/py27/bin/python {R}tools/mtag/mtag.py --sumstats {",".join(I + n + ".txt" for n in nm)} --ld_ref_panel {R}tools/mtag/ld_ref_panel/eur_w_ld_chr/ '
     f'--out {O}mtag_{st} --n_min 0.0 --maf_min 0.01 --stream_stdout --force')
r = subprocess.run(c, shell=True, capture_output=True, text=True); open(O + f'mtag_{st}.run.log', 'w').write(r.stdout[-50000:] + r.stderr[-20000:])
if r.returncode: raise RuntimeError(r.stdout[-3000:] + r.stderr[-3000:])
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
log = open(O + f'mtag_{st}.log').read(); blk = log[log.index('Summary of MTAG results'):].split('\n')[3:3 + len(TR)]; rows = []
for k, (t, line) in enumerate(zip(TR, blk), 1):
    t = '3MSE' if t == 'MMSE3' else t; n = f'mtag_{st}_{t}'; f = line.split(); neq = max(int(round(float(f[-1]))), 50)
    d = pd.read_csv(O + f'mtag_{st}_trait_{k}.txt', sep='\t').merge(hm[['ID', 'rsid', 'chr', 'pos38']].rename(columns={'rsid': 'SNP'}), on='SNP')
    d['n_eff'] = neq
    s = d.rename(columns={'A1': 'a1', 'A2': 'a0', 'mtag_beta': 'beta', 'mtag_se': 'beta_se', 'mtag_pval': 'p'})
    s[['ID', 'chr', 'pos38', 'a1', 'a0', 'beta', 'beta_se', 'p', 'n_eff']].to_csv(A + f'sst/{n}.tsv', sep='\t', index=False)
    s.rename(columns={'a1': 'A1', 'a0': 'A2', 'beta': 'BETA', 'beta_se': 'SE'})[['SNP', 'A1', 'A2', 'BETA', 'SE']].to_csv(A + f'prscs_in/{n}.txt', sep='\t', index=False)
    open(A + f'prscs_in/{n}.n', 'w').write(str(neq))
    rows.append(dict(set=st, name=n, n_snps=len(d), gwas_equiv_N=neq, mean_chi2_gwas=float(f[-3]), mean_chi2_mtag=float(f[-2]))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(A + f'mtag/MTAG_SUMMARY_{st}.tsv', sep='\t', index=False)
open(A + f'mtag/prscs_tasks_{st}.txt', 'w').write(''.join(f'{r["name"]} {c} {LD[anc]}\n' for r in rows for c in range(1, 23))); print('DONE')
