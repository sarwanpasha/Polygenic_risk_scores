#!/usr/bin/env python3
# 323 (2026-11-21, tool audit fix 3): PRS-alone AUC and AD-GWAS vs cognition-GWAS delta AUC for one TEST x OUTCOME, with the model chosen
# INSIDE each CV training fold and every score pointing in its expected direction (AD and Braak PRS +, cognition PRS -, UKB traits by
# their coding). Scores: PCs regressed out within the evaluation people, standardised per column, multiplied by the expected sign.
# 5-fold stratified CV (seed 42), the same folds for every score of a TEST x OUTCOME, so the out-of-fold (OOF) scores are paired; for a
# grid tool (C+T thresholds, lassosum2a, LDpred2-grid) the column with the highest SIGNED AUC in the 4 training folds scores the held-out
# fold; single-score tools are used as they are. AUC + DeLong CI per score, paired DeLong per pair, OR per SD from logistic on the OOF score.
# People: same rules as 316 (age rule for clinical AD; everyone in any training GWAS used here removed; ADNI cross-study duplicates).
# Training: within ADSP (Set B tests) = ADSP Set A GWAS (adspNHW_*, adspHispanic_*, adspAsian_AD); every other cohort = full ADSP (fa*).
# Tools: prsice2 (fine grid, replaces C+T and 9-threshold PRSice-2), lassosum2a, prscs, ldpred2g, sbayesrc, megaprsa (APOE region kept everywhere).
# 2026-11-22: NHW tests also get the ADSP autopsy Braak GWAS (Braak 0-6 and Braak V-VI) and the Braak comparisons (int_ad_np, int_cog_np, ext_*_np).
# Usage: 323_v2_auc.py TEST OUTCOME   (OUTCOME = AD for clinical diagnosis, or an np outcome code: braak56, cerad23, av45pos, csfabpos, csfptaupos)
# Output results/v2/auc/TEST__OUTCOME.single.tsv and .pairs.tsv
import sys, os, numpy as np, pandas as pd, statsmodels.api as sm
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
from prs_stats import delong
te, OC = sys.argv[1], sys.argv[2]; td = TESTS[te]; O = R + 'results/v2/auc/'; os.makedirs(O, exist_ok=True)
PCS = [f'PC{i}' for i in range(1, 11)]; METHODS = ['prsice2', 'lassosum2a', 'prscs', 'ldpred2g', 'sbayesrc', 'megaprsa']
ANC = td['anc']; ga = {'NHW': 'NHW', 'NHB': 'NHB', 'Hispanic': 'Hispanic', 'Asian': 'Asian'}[ANC]
TR = ('adsp' if te.startswith('adsp') else 'fa') + ga
TRAITS = [t for t in ['AD', 'MEM', 'EXF', 'LAN'] if f'{TR}_{t}' in SST]
if f'{TR}_AD' not in SST or ('tests' in SST[f'{TR}_AD'] and te not in SST[f'{TR}_AD']['tests']): print('no training set for', te); sys.exit(0)
UKB = ['ukbPAIRS', 'ukbPROSP', 'ukbNUMMEM', 'ukbFI', 'ukbRT']; USIGN = {'ukbPAIRS': 1, 'ukbRT': 1, 'ukbPROSP': -1, 'ukbNUMMEM': -1, 'ukbFI': -1}
SIGN = {'AD': 1, 'MEM': -1, 'EXF': -1, 'LAN': -1}
W = [(f'{TR}_{t}', SIGN[t], t) for t in TRAITS]
if ANC == 'NHW':
    for g, lab in [('uffEUR', 'uffAD'), ('bl26main', 'bl26AD')]:
        w = f'lf_{g}_{te}' if f'lf_{g}_{te}' in SST else g; W.append((w, 1, lab))
    W += [(u, USIGN[u], u) for u in UKB]
    nb = 'npadspA' if te == 'adspNHW' else 'npadsp'   # 2026-11-22: ADSP autopsy Braak GWAS (Set A autopsies for ADSP Set B)
    W += [(f'{nb}_BRAAK', 1, 'BRAAK'), (f'{nb}_B56', 1, 'B56')]
def apoe(f):
    a = pd.read_csv(f, sep=r'\s+', dtype={'IID': str})
    if 'APOE4' in a.columns: return a[['IID', 'APOE4']]
    c = a.columns[-1]; return pd.DataFrame({'IID': a.IID, 'APOE4': a[c] if c.rsplit('_', 1)[1] == 'C' else 2 - a[c]})
def pcs(f):
    p = pd.read_csv(f, sep=r'\s+', dtype=str).rename(columns={'#IID': 'IID', '#FID': 'FID'}); p = p[['IID'] + PCS]; p[PCS] = p[PCS].astype(float); return p
# phenotype
if OC == 'AD':
    B = pd.read_csv(td['pheno'], sep='\t', dtype={'IID': str}); B['AD'] = pd.to_numeric(B.AD, errors='coerce'); B = B[B.AD.isin([0, 1])]
    B['Age'] = pd.to_numeric(B.Age, errors='coerce'); B['Age'] = B.Age.where(B.Age <= 90, 91); B = B[((B.AD == 1) & (B.Age >= 60)) | ((B.AD == 0) & (B.Age >= 65))]
else:
    f = C + f'np/pheno/{te}__{OC}.tsv'
    if not os.path.exists(f): f = R + f'tmp/np321/{te}__{OC}.tsv'
    B = pd.read_csv(f, sep='\t', dtype={'IID': str}).rename(columns={'Y': 'AD'}); B['AD'] = pd.to_numeric(B.AD, errors='coerce'); B = B[B.AD.isin([0, 1])]
B = B[['IID', 'AD']].merge(pcs(td['pcs']), on='IID')
# remove anyone in a training GWAS used here (same cohort), plus ADNI duplicates of other studies (as 316)
xd = set(); np_ = 'npadspA' if te == 'adspNHW' else 'npadsp'
for w in [x[0] for x in W] + ([f'{np_}_BRAAK', f'{np_}_B56'] if ANC == 'NHW' else []):
    if w not in SST: continue
    keep = SST[w]['keep']
    if keep and os.path.exists(keep) and SST[w]['cohort'] == td['cohort']:
        k = pd.read_csv(keep, sep=r'\s+', header=None, dtype=str); xd |= set(k[k.columns[-1]]) | set(k[0])
    if td['cohort'] == 'ADNI' and keep and SST[w]['cohort'] in ('ADSP', 'FHS', 'MESA', 'WHI', 'HCHS/SOL'):
        xf = C + f'adni/xdup/{os.path.basename(keep)}__{te}.ids'
        if os.path.exists(xf): xd |= set(open(xf).read().split())
B = B[~B.IID.isin(xd)].reset_index(drop=True)
def load(m, w, sg):
    f = A + f'{m}/{w}__{te}.all.tsv'
    if not os.path.exists(f): return None
    x = pd.read_csv(f, sep='\t', dtype={'IID': str}); d = B[['IID'] + PCS].merge(x, on='IID')
    cols = [c for c in x.columns if c != 'IID' and d[c].std() > 0]
    if not cols: return None
    X = sm.add_constant(d[PCS]); Z = {}
    for c in cols:
        r_ = d[c] - sm.OLS(d[c], X).fit().fittedvalues; Z[c] = sg * (r_ - r_.mean()) / r_.std()
    return pd.DataFrame(Z).set_index(d.IID.values)
S = {}
for m in METHODS:
    for w, sg, lab in W:
        z = load(m, w, sg)
        if z is not None: S[(m, lab)] = (w, z)
if not S: print('no scores'); sys.exit(0)
# 2026-11-22: multi-trait tools (MTAG -> PRS-CS, wMT-SBLUP, mtPGS and mr.mash with the APOE region kept). Cognition targets of the cognition-only
# set (MEM, EXF, LAN; sign -1) and, for NHW, the AD target of the AD + cognition set (<tool>_<train>adcog_AD; sign +1). They are scored on the same
# people as the single-trait tools (a multi-trait score that misses people is dropped), so int_ad_cog also compares the multi-trait AD target with
# each multi-trait cognition target within a tool.
MTM = ['mtag', 'wmt', 'mtpgsa', 'mrmasha']
for m in MTM:
    MW = [(f'{m}_{TR}_{t}', SIGN[t], t) for t in ['MEM', 'EXF', 'LAN']] + ([(f'{m}_{TR}adcog_AD', 1, 'AD')] if ANC == 'NHW' else [])
    for w, sg, lab in MW:
        z = load(m, w, sg)
        if z is not None: S[(m, lab)] = (w, z)

ids = sorted(set.intersection(*[set(z.index) for k_, (_, z) in S.items() if k_[0] in METHODS]) & set(B.IID))
for k_ in [k_ for k_, (_, z) in S.items() if k_[0] not in METHODS and not set(ids) <= set(z.index)]: print('dropped (missing people)', k_); S.pop(k_)
y = B.set_index('IID').loc[ids].AD.values.astype(int); N, ncase = len(y), int(y.sum())
print(te, OC, 'N', N, 'cases', ncase, 'scores', len(S), flush=True)
folds = list(StratifiedKFold(5, shuffle=True, random_state=42).split(np.zeros(N), y))
OOF, CH = {}, {}
for k, (w, z) in S.items():
    Z = z.loc[ids]; o = np.zeros(N); ch = []
    for tr, ts in folds:
        if Z.shape[1] == 1: c = Z.columns[0]
        else: c = max(Z.columns, key=lambda c_: roc_auc_score(y[tr], Z[c_].values[tr]))
        o[ts] = Z[c].values[ts]; ch.append(str(c))
    OOF[k] = o; CH[k] = ch
def orsd(s):
    f_ = sm.Logit(y, sm.add_constant(s)).fit(disp=0); b, se = f_.params[1], f_.bse[1]
    return np.exp(b), np.exp(b - 1.959964 * se), np.exp(b + 1.959964 * se), f_.pvalues[1]
rows = []
for (m, lab), o in OOF.items():
    a, lo, hi, p = delong(y, o); orr = orsd(o)
    rows.append(dict(test=te, outcome=OC, method=m, score=lab, weights=S[(m, lab)][0], N=N, cases=ncase, AUC=a, AUC_lo=lo, AUC_hi=hi, p_AUC=p,
                     OR=orr[0], OR_lo=orr[1], OR_hi=orr[2], p_OR=orr[3], n_models=S[(m, lab)][1].shape[1], chosen=','.join(CH[(m, lab)])))
pd.DataFrame(rows).to_csv(O + f'{te}__{OC}.single.tsv', sep='\t', index=False)
P = []
pairs = [('int_ad_cog', 'AD', t) for t in ['MEM', 'EXF', 'LAN']] + [(f'ext_{g}_ukb', g, u) for g in ['uffAD', 'bl26AD'] for u in UKB]
pairs += [('int_ad_np', 'AD', x) for x in ['BRAAK', 'B56']] + [('int_cog_np', c, 'BRAAK') for c in ['MEM', 'EXF', 'LAN']] + \
    [(f'ext_{g}_np', g, x) for g in ['uffAD', 'bl26AD'] for x in ['BRAAK', 'B56']] + [('ext_ukb_np', u, 'BRAAK') for u in UKB]
for fig, a_, b_ in pairs:
    for m in METHODS + MTM:
        if (m, a_) not in OOF or (m, b_) not in OOF: continue
        d, lo, hi, p = delong(y, OOF[(m, a_)], OOF[(m, b_)])
        P.append(dict(test=te, outcome=OC, fig=fig, first=a_, second=b_, method=m, N=N, cases=ncase, AUC1=roc_auc_score(y, OOF[(m, a_)]), AUC2=roc_auc_score(y, OOF[(m, b_)]), delta=d, lo=lo, hi=hi, p=p))
pd.DataFrame(P).to_csv(O + f'{te}__{OC}.pairs.tsv', sep='\t', index=False); print('done', len(rows), len(P))
