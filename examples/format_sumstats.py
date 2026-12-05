#!/usr/bin/env python3
"""Convert the example GWAS summary statistics (simulate_data.py format) to the input format of each tool.

Input columns: SNP CHR BP A1 A2 FREQ BETA SE Z P N [N_CASE N_CONTROL]; A1 is the effect allele.
For case-control GWAS, the effective sample size 4 / (1/N_CASE + 1/N_CONTROL) is used where a tool asks for N.

Writes OUT/<TRAIT>.<format> for: prsice, prscs, sbayesrc (.ma), ldak (MegaPRS), mtag, gemma (mtPGS).
Example: python format_sumstats.py --dir dummy --out dummy/fmt --traits AD MEM EXF LAN
"""
import argparse, os
import numpy as np, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument('--dir', default='dummy'); ap.add_argument('--out', default='dummy/fmt')
ap.add_argument('--traits', nargs='+', default=['AD', 'MEM', 'EXF', 'LAN'])
a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
for t in a.traits:
    s = pd.read_csv(os.path.join(a.dir, f'sumstats_{t}.tsv'), sep='\t')
    neff = (4 / (1 / s.N_CASE + 1 / s.N_CONTROL)).round().astype(int) if 'N_CASE' in s else s.N
    o = lambda ext: os.path.join(a.out, f'{t}.{ext}')
    s[['SNP', 'CHR', 'BP', 'A1', 'A2', 'BETA', 'SE', 'P']].to_csv(o('prsice'), sep='\t', index=False)          # PRSice-2 base file
    s[['SNP', 'A1', 'A2', 'BETA', 'P']].to_csv(o('prscs'), sep='\t', index=False)                              # PRS-CS --sst_file
    pd.DataFrame({'SNP': s.SNP, 'A1': s.A1, 'A2': s.A2, 'freq': s.FREQ, 'b': s.BETA, 'se': s.SE, 'p': s.P,
                  'N': neff}).to_csv(o('ma'), sep='\t', index=False)                                           # SBayesRC (GCTB COJO format)
    pd.DataFrame({'Predictor': s.SNP, 'A1': s.A1, 'A2': s.A2, 'n': neff, 'Z': s.Z}).to_csv(o('ldak'), sep='\t', index=False)  # LDAK / MegaPRS
    pd.DataFrame({'snpid': s.SNP, 'chr': s.CHR, 'bpos': s.BP, 'a1': s.A1, 'a2': s.A2, 'freq': s.FREQ, 'z': s.Z,
                  'pval': s.P, 'n': neff}).to_csv(o('mtag'), sep='\t', index=False)                            # MTAG
    pd.DataFrame({'chr': s.CHR, 'rs': s.SNP, 'ps': s.BP, 'n_mis': 0, 'n_obs': neff, 'allele1': s.A1, 'allele0': s.A2,
                  'af': s.FREQ, 'beta': s.BETA, 'se': s.SE, 'p_wald': s.P}).to_csv(o('assoc.txt'), sep='\t', index=False)  # GEMMA-style (mtPGS)
    print(f'{t}: {len(s)} SNPs, N used = {int(np.median(neff))}')
