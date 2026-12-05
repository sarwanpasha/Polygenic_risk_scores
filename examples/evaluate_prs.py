#!/usr/bin/env python3
"""Evaluate polygenic scores for a binary outcome, as in the analysis pipeline.

Steps (all inside the test participants):
  1. each candidate score column is residualized on the genetic principal components, standardized,
     and multiplied by its expected sign (+1 if higher score = higher risk, -1 if higher score = better cognition);
  2. participants are split once into K stratified folds (fixed seed); for a method with several candidate
     models, the column with the highest AUC in the K-1 training folds scores the held-out fold
     (no model is chosen on the people it is evaluated on); out-of-fold scores are pooled;
  3. AUC with DeLong 95% CI and p (AUC vs 0.5), odds ratio per SD (logistic regression, no covariates);
  4. base model (outcome ~ covariates) and full model (covariates + score), fitted in the training folds and
     evaluated in the held-out fold; full vs base compared with the paired DeLong test;
  5. optional: a second score set (--compare) evaluated on the same folds and compared with the paired DeLong test.

Example:
  python evaluate_prs.py --scores out/prsice_AD.scores.tsv --pheno dummy/pheno.tsv --ids dummy/test.ids \
      --outcome AD --sign 1 --compare out/prsice_MEM.scores.tsv --compare-sign -1
"""
import argparse, sys
import numpy as np, pandas as pd
from prs_utils import auc_delong, delong_paired, logistic

def prep(S, P, pcs, sign):
    X = np.column_stack([np.ones(len(P)), P[pcs].to_numpy(float)])
    out = {}
    for c in S.columns:
        v = S[c].to_numpy(float)
        if np.nanstd(v) == 0: continue
        r = v - X @ np.linalg.lstsq(X, v, rcond=None)[0]
        out[c] = sign * (r - r.mean()) / r.std()
    return pd.DataFrame(out, index=S.index)

def folds(y, k, seed):
    rng = np.random.default_rng(seed); f = np.empty(len(y), int)
    for v in np.unique(y):
        w = np.where(y == v)[0]; rng.shuffle(w); f[w] = np.arange(len(w)) % k
    return f

def oof_score(Z, y, f):
    s = np.empty(len(y)); chosen = []
    for k in np.unique(f):
        tr = f != k
        best = max(Z.columns, key=lambda c: auc_delong(y[tr], Z[c].to_numpy()[tr])[0])
        s[~tr] = Z[best].to_numpy()[~tr]; chosen.append(best)
    return s, chosen

def oof_model(Xc, y, f):
    pred = np.empty(len(y))
    for k in np.unique(f):
        tr = f != k; w, _ = logistic(y[tr], Xc[tr]); pred[~tr] = np.column_stack([np.ones((~tr).sum()), Xc[~tr]]) @ w
    return pred

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--scores', required=True, help='TSV: IID + one or more score columns (candidate models)')
    ap.add_argument('--pheno', required=True); ap.add_argument('--outcome', default='AD')
    ap.add_argument('--ids', help='file with the test IIDs (one per line); default: all')
    ap.add_argument('--pcs', nargs='*', default=['PC1', 'PC2', 'PC3', 'PC4'])
    ap.add_argument('--covars', nargs='*', default=['Age', 'Sex', 'APOE4'], help='base-model covariates')
    ap.add_argument('--sign', type=float, default=1.0); ap.add_argument('--compare'); ap.add_argument('--compare-sign', type=float, default=1.0)
    ap.add_argument('--folds', type=int, default=5); ap.add_argument('--seed', type=int, default=42); ap.add_argument('--out')
    a = ap.parse_args()
    P = pd.read_csv(a.pheno, sep='\t', dtype={'IID': str})
    if a.ids: P = P[P.IID.isin(set(pd.read_csv(a.ids, header=None, dtype=str)[0]))]
    S1 = pd.read_csv(a.scores, sep='\t', dtype={'IID': str}).set_index('IID')
    S2 = pd.read_csv(a.compare, sep='\t', dtype={'IID': str}).set_index('IID') if a.compare else None
    keep = P.IID[P.IID.isin(S1.index) & (P.IID.isin(S2.index) if S2 is not None else True)]
    P = P.set_index('IID').loc[keep].dropna(subset=[a.outcome] + a.pcs + a.covars)
    y = P[a.outcome].to_numpy(int); f = folds(y, a.folds, a.seed)
    Z1 = prep(S1.loc[P.index], P, a.pcs, a.sign); s1, ch1 = oof_score(Z1, y, f)
    auc, lo, hi, p = auc_delong(y, s1); b, se = logistic(y, s1[:, None])
    base = oof_model(P[a.covars].to_numpy(float), y, f)
    full = oof_model(np.column_stack([P[a.covars].to_numpy(float), s1]), y, f)
    ab = auc_delong(y, base); af = auc_delong(y, full); dfb = delong_paired(y, full, base)
    rows = [dict(N=len(y), cases=int(y.sum()), candidate_models=Z1.shape[1], AUC_PRS=auc, AUC_lo=lo, AUC_hi=hi, p_AUC=p,
                 OR_per_SD=np.exp(b[1]), OR_lo=np.exp(b[1] - 1.96 * se[1]), OR_hi=np.exp(b[1] + 1.96 * se[1]),
                 AUC_base=ab[0], AUC_full=af[0], dAUC_full_base=dfb[0], p_full_vs_base=dfb[3], models_chosen=';'.join(map(str, ch1)))]
    if S2 is not None:
        Z2 = prep(S2.loc[P.index], P, a.pcs, a.compare_sign); s2, ch2 = oof_score(Z2, y, f)
        d = delong_paired(y, s1, s2)
        rows[0].update(AUC_compare=auc_delong(y, s2)[0], dAUC_vs_compare=d[0], dAUC_lo=d[1], dAUC_hi=d[2], p_paired_DeLong=d[3])
    R = pd.DataFrame(rows)
    for k, v in R.iloc[0].items(): print(f'{k:20s} {v:.4g}' if isinstance(v, (float, np.floating)) else f'{k:20s} {v}')
    if a.out: R.to_csv(a.out, sep='\t', index=False)

if __name__ == '__main__':
    main()
