#!/usr/bin/env python3
"""Score per-allele weights in PLINK 1 genotypes (numpy only; an alternative to `plink2 --score`).

weights TSV: SNP, A1 and one or more weight columns (each column = one candidate model).
Example: python score_prs.py --bfile dummy/geno --weights out/lassosum2_AD.weights.tsv --ids dummy/test.ids --out out/lassosum2_AD.scores.tsv
"""
import argparse, pandas as pd
from prs_utils import score
ap = argparse.ArgumentParser(); ap.add_argument('--bfile', required=True); ap.add_argument('--weights', required=True)
ap.add_argument('--ids'); ap.add_argument('--out', required=True)
a = ap.parse_args()
w = pd.read_csv(a.weights, sep=r'\s+')
keep = list(pd.read_csv(a.ids, header=None, dtype=str)[0]) if a.ids else None
S = score(a.bfile, w, keep=keep); S.to_csv(a.out, sep='\t', index=False)
print(f'scored {S.shape[0]} people x {S.shape[1] - 1} weight columns -> {a.out}')
