#!/usr/bin/env python3
# 325 (2026-11-21, v2): PRSice-2 v2.3.5 with a fine-grained p-value threshold grid replaces both the 9-threshold C+T and the 9-threshold
# PRSice-2 runs (those two were the same clumping + thresholding recipe with the same settings and gave identical scores).
# Clumping as before: r2 0.1, 250 kb, test genotypes as LD reference (same ancestry), HM3 variants. APOE region KEPT (whole genome only).
# Grid: 50 log-spaced thresholds 5e-8..1e-3 plus 0.001..1 in steps of 0.005 (and 1): 250 thresholds; --fastscore --no-regress --all-score,
# score = sum. The threshold is chosen later inside each CV training fold (323_v2_auc.py), like the grid tools.
# Usage: 325_prsice_v2.py SST TEST   ->  prs/c7/prsice2/SST__TEST.all.tsv (IID + one column per threshold, named Pt_<thr>)
import sys, os, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
PR = 'PRSice_linux'
nm, te = sys.argv[1:3]; T = TESTS[te]['bed']; pair = f'{nm}__{te}'
W = A + f'prsice2_work/{pair}/'; os.makedirs(W, exist_ok=True); os.makedirs(A + 'prsice2', exist_ok=True)
TH = sorted(set([float(f'{x:.3g}') for x in np.logspace(np.log10(5e-8), -3, 50)] + [round(x, 3) for x in np.arange(0.001, 1.0, 0.005)] + [1.0]))
ss = pd.read_csv(A + f'sst/{nm}.tsv', sep='\t', dtype={'ID': str})
bim = pd.read_csv(T + '.bim', sep='\t', header=None, usecols=[1], dtype=str)[1]
ss = ss[ss.ID.isin(set(bim))].rename(columns={'ID': 'SNP', 'chr': 'CHR', 'pos38': 'BP', 'a1': 'A1', 'a0': 'A2', 'beta': 'BETA', 'p': 'P'})
ss = ss[ss.P > 0]
base = W + 'base.tsv'; ss[['SNP', 'CHR', 'BP', 'A1', 'A2', 'BETA', 'P']].to_csv(base, sep='\t', index=False)
out = W + 'prsice'
c = (f'{PR} --base {base} --snp SNP --chr CHR --bp BP --A1 A1 --A2 A2 --stat BETA --beta --pvalue P --target {T} --clump-kb 250 --clump-r2 0.1 '
     f'--clump-p 1 --bar-levels {",".join(str(float(t)) for t in TH)} --fastscore --no-full --no-regress --all-score --score sum --thread 8 --memory 60Gb --out {out}')
r = subprocess.run(c, shell=True, capture_output=True, text=True)
if r.returncode: raise RuntimeError(c[:300] + r.stdout[-2000:] + r.stderr[-2000:])
s = pd.read_csv(out + '.all_score', sep=r'\s+', dtype={'IID': str}).drop(columns=['FID'], errors='ignore')
s.to_csv(A + f'prsice2/{pair}.all.tsv', sep='\t', index=False, float_format='%.6g')
print('PRSice2', pair, 'N', len(s), 'thresholds', s.shape[1] - 1, flush=True)
