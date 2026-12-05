#!/usr/bin/env python3
# 336b (2026-12-04, request): as 336, plus the multi-trait AD targets (MTAG->PRS-CS, wMT-SBLUP, mtPGS, mr.mash; NHW only) for the
# single-trait vs multi-trait table. Output results/v2/basefull_mt/TEST__OUTCOME.tsv. Copy of 336 (336 itself unchanged).
# Reuses 323_v2_auc.py (read only, executed in parts) for the same people, scores, PC residualisation, folds and in-fold model choice
# (out-of-fold AD PRS). Models (as 168_c7_auc.py): base = Age + Sex + APOE e4 dose; full = base + AD PRS. Logistic models are fitted in the
# 4 training folds and predict the held-out fold (5-fold stratified CV, seed 42, complete cases for Age/Sex/APOE e4), so base and full AUC
# are out-of-fold like the PRS-only AUC. DeLong: full vs base (paired). FHS: APOE e4 file holds low-quality dosages -> base = Age + Sex.
# Usage: 336_v2_base_full.py TEST OUTCOME. Output results/v2/basefull/TEST__OUTCOME.tsv
import sys, os, numpy as np, pandas as pd
R0 = '/path/to/project/'
src = open(R0 + 'scripts/323_v2_auc.py').read()
p1 = src[:src.index('S = {}\nfor m in METHODS:')]
p2 = src[src.index('S = {}\nfor m in METHODS:'):src.index('ids = sorted(')]
p3 = src[src.index('ids = sorted('):src.index('def orsd(s):')]
exec(p1)
W = [x for x in W if x[2] == 'AD']
exec(p2)
for k_ in [k_ for k_ in list(S) if k_[1] != 'AD']: S.pop(k_)
exec(p3)
import statsmodels.api as sm
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
from prs_stats import delong
ph = pd.read_csv(td['pheno'], sep='\t', dtype={'IID': str})
sexc = 'Female' if 'Female' in ph.columns else ('Sex' if 'Sex' in ph.columns else None)
cv = pd.DataFrame({'IID': ph.IID, 'Age': pd.to_numeric(ph.get('Age'), errors='coerce')})
if sexc == 'Female': cv['Female'] = pd.to_numeric(ph.Female, errors='coerce')
elif sexc == 'Sex':
    s = pd.to_numeric(ph.Sex, errors='coerce'); cv['Female'] = np.where(s.isin([2]), 1, np.where(s.isin([1]), 0, np.where(s.isin([0]), 1, np.nan))) if s.max() == 2 else s
cv['Age'] = cv.Age.where(cv.Age <= 90, 91)
ap = apoe(td['apoe']); ap['APOE4'] = pd.to_numeric(ap.APOE4, errors='coerce').round()
cv = cv.drop_duplicates('IID').merge(ap.drop_duplicates('IID'), on='IID', how='left')
COV = ['Age', 'Female'] + ([] if td['cohort'] == 'FHS' else ['APOE4'])
D = pd.DataFrame({'IID': ids, 'y': y}).merge(cv, on='IID', how='left')
for (m, lab), o in OOF.items(): D[m] = o
cc = D.dropna(subset=COV).reset_index(drop=True)
cov = [c for c in COV if cc[c].nunique() > 1]
yy = cc.y.values.astype(int)
fo = list(StratifiedKFold(5, shuffle=True, random_state=42).split(np.zeros(len(cc)), yy))
def oof(cols):
    o = np.zeros(len(cc))
    for tr, ts in fo:
        X = sm.add_constant(cc[cols], has_constant='add'); f = sm.Logit(yy[tr], X.iloc[tr]).fit(disp=0); o[ts] = f.predict(X.iloc[ts])
    return o
base = oof(cov); ab, abl, abh, _ = delong(yy, base)
rows = []
for m in METHODS + MTM:
    if m not in cc: continue
    full = oof(cov + [m]); af, afl, afh, _ = delong(yy, full); d, dl, dh, p = delong(yy, full, base)
    ap_, apl, aph, pp = delong(yy, cc[m].values)
    rows.append(dict(test=te, outcome=OC, method=m, N_all=N, cases_all=ncase, N=len(cc), cases=int(yy.sum()), covariates='+'.join(cov),
                     AUC_prs_cc=ap_, p_prs_cc=pp, AUC_base=ab, AUC_base_lo=abl, AUC_base_hi=abh, AUC_full=af, AUC_full_lo=afl, AUC_full_hi=afh,
                     dAUC_full_base=d, dAUC_lo=dl, dAUC_hi=dh, p_full_vs_base=p))
O2 = R0 + 'results/v2/basefull_mt/'; os.makedirs(O2, exist_ok=True)
pd.DataFrame(rows).to_csv(O2 + f'{te}__{OC}.tsv', sep='\t', index=False); print('done', te, OC, len(cc), cov)
