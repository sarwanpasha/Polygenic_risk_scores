"""Small, dependency-light helpers used by the examples (numpy, scipy, pandas only).

read_bed      read a PLINK 1 .bed/.bim/.fam into an (n x m) matrix of A1 allele counts
score         polygenic score = genotype (A1 counts) x per-allele weights, for one or more weight columns
auc_delong    AUC with DeLong variance; delong_paired compares two scores in the same people
logistic      logistic regression by Newton-Raphson (coefficients and standard errors)
"""
import numpy as np, pandas as pd
from scipy import stats

def read_bed(prefix, keep=None):
    bim = pd.read_csv(prefix + '.bim', sep=r'\s+', header=None, names=['CHR', 'SNP', 'CM', 'BP', 'A1', 'A2'])
    fam = pd.read_csv(prefix + '.fam', sep=r'\s+', header=None, usecols=[1], names=['IID'], dtype=str)
    n, m = len(fam), len(bim); nb = (n + 3) // 4
    raw = np.fromfile(prefix + '.bed', dtype=np.uint8)
    assert raw[:3].tolist() == [0x6c, 0x1b, 0x01], 'not a SNP-major PLINK 1 .bed file'
    raw = raw[3:].reshape(m, nb)
    codes = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=2).reshape(m, nb * 4)[:, :n]
    lut = np.array([2, np.nan, 1, 0])                      # 00 hom A1, 01 missing, 10 het, 11 hom A2
    G = lut[codes].T
    if keep is not None:
        k = fam.IID.isin(set(keep)).to_numpy(); G, fam = G[k], fam[k].reset_index(drop=True)
    return G, bim, fam

def score(prefix, weights, snp_col='SNP', a1_col='A1', keep=None):
    """weights: DataFrame with SNP, A1 and one or more weight columns (per-allele effects of A1)."""
    G, bim, fam = read_bed(prefix, keep)
    w = weights.set_index(snp_col)
    cols = [c for c in w.columns if c != a1_col]
    idx = bim.SNP.isin(w.index).to_numpy(); b = bim[idx]
    W = w.loc[b.SNP, cols].to_numpy(float)
    flip = (w.loc[b.SNP, a1_col].to_numpy() != b.A1.to_numpy())    # weight given for the other allele
    W[flip] *= -1                                                    # A1 count of the other allele = 2 - count; the constant does not affect ranking
    Gs = G[:, idx]; Gs = np.where(np.isnan(Gs), np.nanmean(Gs, 0), Gs)
    S = Gs @ W
    return pd.DataFrame(S, columns=cols).assign(IID=fam.IID.values)[['IID'] + cols]

def _midrank(x):
    o = np.argsort(x); r = np.empty(len(x)); xs = x[o]; i = 0
    while i < len(x):
        j = i
        while j < len(x) and xs[j] == xs[i]: j += 1
        r[o[i:j]] = 0.5 * (i + j - 1) + 1; i = j
    return r

def _delong_parts(y, s):
    pos, neg = s[y == 1], s[y == 0]; m, n = len(pos), len(neg)
    tx, ty, tz = _midrank(pos), _midrank(neg), _midrank(np.concatenate([pos, neg]))
    auc = (tz[:m].sum() - m * (m + 1) / 2) / (m * n)
    v10 = (tz[:m] - tx) / n; v01 = 1 - (tz[m:] - ty) / m
    return auc, v10, v01

def auc_delong(y, s, alpha=0.05):
    y = np.asarray(y); s = np.asarray(s, float)
    auc, v10, v01 = _delong_parts(y, s)
    var = np.var(v10, ddof=1) / len(v10) + np.var(v01, ddof=1) / len(v01)
    z = stats.norm.ppf(1 - alpha / 2); se = np.sqrt(var)
    p = 2 * stats.norm.sf(abs(auc - 0.5) / se)
    return auc, auc - z * se, auc + z * se, p

def delong_paired(y, s1, s2):
    y = np.asarray(y)
    a1, x1, y1 = _delong_parts(y, np.asarray(s1, float)); a2, x2, y2 = _delong_parts(y, np.asarray(s2, float))
    S10 = np.cov(np.vstack([x1, x2])); S01 = np.cov(np.vstack([y1, y2]))
    var = (S10[0, 0] + S10[1, 1] - 2 * S10[0, 1]) / len(x1) + (S01[0, 0] + S01[1, 1] - 2 * S01[0, 1]) / len(y1)
    d = a1 - a2; se = np.sqrt(var)
    return d, d - 1.96 * se, d + 1.96 * se, 2 * stats.norm.sf(abs(d) / se)

def logistic(y, X, iters=50):
    X = np.column_stack([np.ones(len(y)), X]); w = np.zeros(X.shape[1])
    for _ in range(iters):
        p = 1 / (1 + np.exp(-X @ w)); H = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.solve(H, X.T @ (y - p)); w += step
        if np.abs(step).max() < 1e-10: break
    return w, np.sqrt(np.diag(np.linalg.inv(H)))
