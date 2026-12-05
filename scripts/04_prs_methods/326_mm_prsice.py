#!/usr/bin/env python3
# 326 (2026-11-21, v2): PRSice-2 v2.3.5 (fine grid, same settings as 325_prsice_v2.py) for the association cohorts MESA (4 groups), MHAS
# and U19 (all, and cognitively unimpaired u19_cu), so PRSice-2 can enter the association analysis alongside the other v2 tools.
# PRSice-2 clumps on target genotypes: here the target is the cohort's genotypes restricted to the group's keep file (--keep and
# --ld-keep), so the LD reference is the same ancestry group of the same cohort. Weights as in 300_mm_score.py: full-ADSP fa<anc>_{AD,MEM,
# EXF,LAN} of the matching ancestry (Asian: AD only), the ADSP autopsy Braak GWAS npadsp_BRAAK (every set) and Uffelmann of the matching
# ancestry. Usage: 326_mm_prsice.py SST SET [all|noAPOE]  -> prs/c7/mm/prsice2/SST__SET.<ver>.tsv
# 2026-11-22: optional noAPOE version drops chr19:43.9-45.9 Mb with --x-range, as the noAPOE scores of the other tools.
import sys, os, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import R, C, A
PR = 'PRSice_linux'
SETS = {'mesa_NHW': C + 'mm/geno/mesa/all', 'mesa_NHB': C + 'mm/geno/mesa/all', 'mesa_Hispanic': C + 'mm/geno/mesa/all', 'mesa_Asian': C + 'mm/geno/mesa/all',
        'mhas': C + 'mm/geno/mhas/all', 'u19': C + 'mm/geno/u19_all', 'u19_cu': C + 'mm/geno/u19_all'}
nm, st = sys.argv[1:3]; VER = sys.argv[3] if len(sys.argv) > 3 else 'all'; XR = ' --x-range 19:43900000-45900000' if VER == 'noAPOE' else ''
T = SETS[st]; K = C + f'mm/{st}.keep'; pair = f'{nm}__{st}'
W = A + f'prsice2_work/mm/{pair}' + ('_noAPOE/' if VER == 'noAPOE' else '/'); os.makedirs(W, exist_ok=True); os.makedirs(A + 'mm/prsice2', exist_ok=True)
TH = sorted(set([float(f'{x:.3g}') for x in np.logspace(np.log10(5e-8), -3, 50)] + [round(x, 3) for x in np.arange(0.001, 1.0, 0.005)] + [1.0]))
ss = pd.read_csv(A + f'sst/{nm}.tsv', sep='\t', dtype={'ID': str})
bim = pd.read_csv(T + '.bim', sep='\t', header=None, usecols=[1], dtype=str)[1]
ss = ss[ss.ID.isin(set(bim))].rename(columns={'ID': 'SNP', 'chr': 'CHR', 'pos38': 'BP', 'a1': 'A1', 'a0': 'A2', 'beta': 'BETA', 'p': 'P'})
ss = ss[ss.P > 0]
base = W + 'base.tsv'; ss[['SNP', 'CHR', 'BP', 'A1', 'A2', 'BETA', 'P']].to_csv(base, sep='\t', index=False)
out = W + 'prsice'
c = (f'{PR} --base {base} --snp SNP --chr CHR --bp BP --A1 A1 --A2 A2 --stat BETA --beta --pvalue P --target {T} --keep {K} --ld {T} --ld-keep {K} '
     f'--clump-kb 250 --clump-r2 0.1 --clump-p 1 --bar-levels {",".join(str(float(t)) for t in TH)} --fastscore --no-full --no-regress --all-score '
     f'--score sum --thread 4 --memory 30Gb{XR} --out {out}')
r = subprocess.run(c, shell=True, capture_output=True, text=True)
if r.returncode: raise RuntimeError(c[:300] + r.stdout[-2000:] + r.stderr[-2000:])
s = pd.read_csv(out + '.all_score', sep=r'\s+', dtype={'IID': str}).drop(columns=['FID'], errors='ignore')
s.to_csv(A + f'mm/prsice2/{pair}.{VER}.tsv', sep='\t', index=False, float_format='%.6g')
print('PRSice2 mm', pair, VER, 'base variants', len(ss), 'N', len(s), 'thresholds', s.shape[1] - 1, flush=True)
