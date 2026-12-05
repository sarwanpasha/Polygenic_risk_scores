#!/usr/bin/env python3
# 301_mm_assoc_v2 (2026-11-22): copy of 301 for the v2 tools. Only change: for multi-model score files the column is the fixed model from
# results/v2/mm_choice.tsv (328_mm_choice_v2.py); PRSice-2 uses the nearest available threshold <= the chosen one; grid tools fall back to
# the nearest grid index if the chosen model is absent or constant/empty in that cohort (columns with no variance are skipped). Run per method with OUTSFX=_v2_<method>.
# 301: association analyses of full-ADSP PRS in cohorts without a clinical diagnosis (MESA White/Black/Hispanic/Chinese, MHAS; no AUC;
#; U19 added the same day). Design follows population-cohort PRS validation (e.g. HRS AD genetic risk scores and memory; HCHS/SOL-INCA
# APOE-region vs non-APOE PRS; multi-ancestry AD PRS vs cognition/MRI/neuropathology): PRS residualised on 10 within-set PCs, standardised.
#  A apoe   PRS (whole genome / APOE region removed) vs APOE e4: Spearman r with e4 dose; e4-carrier % in bottom vs top PRS quartile
#           (Fisher OR, trend p). The APOE-removed PRS is the negative control (expected null); whole-genome PRS is the positive control.
#  B trait  z(cognitive score) ~ PRS + Age + Sex + Education + 10 PCs (whole genome); APOE-removed PRS also with + APOE e4 dose
#           (independent of APOE). Beta per PRS SD, partial R2, top vs bottom quartile difference.
#  C inter  APOE-removed PRS x age, x APOE e4 carrier (plus stratified betas); MHAS: x Native American ancestry proportion.
#  D cmp    AD PRS vs memory/executive/language PRS (same tool): difference in partial R2 per trait, bootstrap NBOOT (default 1,000; 500 in the per-method runs) (95% CI, p).
#  E cor    correlation between PRS (AD, cognition, Braak neuropathology proxy, external AD), APOE removed.
#  F meta   inverse-variance meta-analysis of B across the sets (U19 cognitively unimpaired is a subset of U19 and is left out of the meta-analysis) (memory, executive, language, global), Cochran Q / I2.
# BH FDR within each table. Output results/mm/*.tsv. Usage: 301_mm_assoc.py [methods, comma-separated; default all scored]
import sys, os, glob, numpy as np, pandas as pd, statsmodels.api as sm
from scipy import stats
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import R, C, A
from statsmodels.stats.multitest import multipletests
O = R + 'results/mm/'; os.makedirs(O, exist_ok=True); PCS = [f'PC{i}' for i in range(1, 11)]; rng = np.random.default_rng(7)
SETS = {'mesa_NHW': 'NHW', 'mesa_NHB': 'NHB', 'mesa_Hispanic': 'Hispanic', 'mesa_Asian': 'Asian', 'mhas': 'Hispanic', 'u19': 'Hispanic', 'u19_cu': 'Hispanic'}
SLAB = {'mesa_NHW': 'MESA White', 'mesa_NHB': 'MESA Black', 'mesa_Hispanic': 'MESA Hispanic', 'mesa_Asian': 'MESA Chinese', 'mhas': 'MHAS (Mexico)', 'u19': 'U19 (all with cognition)', 'u19_cu': 'U19 (cognitively unimpaired)'}
EXT = {'NHW': 'uffEUR', 'NHB': 'uffAFR', 'Hispanic': 'uffAMR', 'Asian': 'uffEAS'}
METHODS = sys.argv[1].split(',') if len(sys.argv) > 1 else sorted(os.listdir(A + 'mm'))
NB = int(os.environ.get('NBOOT', '1000')); SFX = os.environ.get('OUTSFX', '')   # per-method runs: OUTSFX=_<method> (BH and meta within method)
z = lambda s: (s - s.mean()) / s.std()
def traits(s, d):
    T = {}
    if s.startswith('mesa'):
        for k, c in [('memory', 'EPIMEM'), ('executive', 'EXECUTIVE'), ('language', 'LANGUAGE'), ('semantic', 'SEMANTIC'), ('working memory', 'WORKING'), ('orientation', 'ORIENTATION'), ('visuospatial', 'SPATIAL')]:
            T[k] = z(d[c])
        G = pd.concat([T[k] for k in list(T)], axis=1); T['global'] = z(G.mean(axis=1).where(G.notna().sum(axis=1) >= 5))
    elif s.startswith('u19'):
        for k, c in [('memory', 'U19_MEM'), ('executive', 'U19_EXF'), ('language', 'U19_LAN')]: T[k] = z(d[c])
        G = pd.concat([T[k] for k in list(T)], axis=1); T['global'] = z(G.mean(axis=1).where(G.notna().sum(axis=1) >= 2))
    else:
        T['memory'] = z(pd.concat([z(d.iwr_18), z(d.dwr_18)], axis=1).mean(axis=1)); T['language'] = z(d.verbal_fluency_num_18)
        T['executive'] = z(pd.concat([z(d.visual_scan_18), z(d.serial7_18)], axis=1).mean(axis=1)); T['visuospatial'] = z(d.construction_18)
        T['visual memory'] = z(d.construction_m_18); T['orientation'] = z(d.orientation_18)
        cs = ['iwr_18', 'dwr_18', 'verbal_fluency_num_18', 'visual_scan_18', 'serial7_18', 'construction_18', 'construction_m_18', 'orientation_18']
        G = pd.concat([z(d[c]) for c in cs], axis=1); T['global'] = z(G.mean(axis=1).where(G.notna().sum(axis=1) >= 6))
        T['daily function (ADL+IADL)'] = z(d.FUNCTIONAL_IMPAIRMENT_ADLplusIADL)
        if 'dementia_nc' in d and d.dementia_nc.notna().sum() > 300: T['dementia, non-clinical algorithm (log OR)'] = d.dementia_nc
    return T
CHD = {(r.method, r.weights): r.column for r in pd.read_csv(R + 'results/v2/mm_choice.tsv', sep='\t').itertuples()}
def pick(M, w, g, cols):
    if not cols: return None
    if len(cols) == 1: return cols[0]
    c = CHD.get((M, w)) or CHD.get((M, f'npadsp_BRAAK__{g}' if w == 'npadsp_BRAAK' else w))
    if c is None: return None
    if c in cols: return c
    if M == 'prsice2':
        v = float(c[3:]); ok = [x for x in cols if float(x[3:]) <= v]
        return max(ok, key=lambda x: float(x[3:])) if ok else min(cols, key=lambda x: float(x[3:]))
    k = int(c[1:]); return min(cols, key=lambda x: abs(int(x[1:]) - k))
def prs_list(g, M):
    L = [('AD', f'fa{g}_AD'), ('memory', f'fa{g}_MEM'), ('executive', f'fa{g}_EXF'), ('language', f'fa{g}_LAN'), ('Braak (neuropathology proxy)', 'npadsp_BRAAK'), ('external AD (Uffelmann 2026)', EXT[g])]
    if M in ('mtag', 'mtpgs', 'mrmash', 'mtpgsa', 'mrmasha', 'wmt'): L = [(f'{t} (multi-trait)', f'{M}_fa{g}_{c}') for t, c in [('memory', 'MEM'), ('executive', 'EXF'), ('language', 'LAN')]]
    return L
def ols(y, X):
    m = sm.OLS(y, sm.add_constant(X), missing='drop').fit(); return m
AP, TR, IN, CM, CO, NN = [], [], [], [], [], []
for M in METHODS:
    for s, g in SETS.items():
        if not os.path.exists(C + f'mm/{s}.tsv'): continue
        d0 = pd.read_csv(C + f'mm/{s}.tsv', sep='\t', dtype={'IID': str})
        pc = pd.read_csv(C + f'mm/{s}.pca.eigenvec', sep='\t', dtype=str).rename(columns={'#IID': 'IID', '#FID': 'FID'})[['IID'] + PCS]; pc[PCS] = pc[PCS].astype(float)
        d0 = d0.merge(pc, on='IID'); T = traits(s, d0); cov = ['Age', 'Sex', 'Educ'] + PCS
        d0['Educ'] = d0.Educ.fillna(d0.Educ.median())
        P = {}
        for lab, w in prs_list(g, M):
            for ver in ['all', 'noAPOE']:
                f = A + f'mm/{M}/{w}__{s}.{ver}.tsv'
                if not os.path.exists(f): continue
                x = pd.read_csv(f, sep='\t', dtype={'IID': str}); col = pick(M, w, g, [c for c in x.columns[1:] if x[c].notna().any() and x[c].std() > 0])  # v2: fixed model from 328
                if col is None: continue
                if M == 'lassosum2' and x.shape[1] > 2: continue
                x = x[['IID', col]].rename(columns={col: 'PRS'}); dd = d0[['IID'] + PCS].merge(x, on='IID')
                r_ = dd.PRS - sm.OLS(dd.PRS, sm.add_constant(dd[PCS])).fit().fittedvalues; P[(lab, ver)] = pd.Series(z(r_).values, index=dd.IID.values)
        if not P: continue
        NN.append(dict(method=M, set=SLAB[s], N=len(d0), e4_carriers=int((d0.APOE4 > 0).sum()), age_mean=round(d0.Age.mean(), 1), prs=';'.join(sorted({k[0] for k in P}))))
        for (lab, ver), pr in P.items():
            d = d0.copy(); d['PRS'] = d.IID.map(pr); d = d[d.PRS.notna()].reset_index(drop=True); tag = dict(method=M, set=SLAB[s], prs=lab, version=ver, N=len(d))
            # A: APOE
            rho, prho = stats.spearmanr(d.PRS, d.APOE4); q = pd.qcut(d.PRS, 4, labels=False); car = (d.APOE4 > 0).astype(int)
            lo, hi = d[q == 0], d[q == 3]; tab = [[int((hi.APOE4 > 0).sum()), int((hi.APOE4 == 0).sum())], [int((lo.APOE4 > 0).sum()), int((lo.APOE4 == 0).sum())]]
            orq, pf = stats.fisher_exact(tab); ptr = sm.Logit(car, sm.add_constant(q.astype(float))).fit(disp=0).pvalues.iloc[1]
            AP.append(dict(**tag, spearman_r_e4=rho, p_spearman=prho, e4_carrier_pct_Q1=100 * tab[1][0] / max(1, sum(tab[1])), e4_carrier_pct_Q4=100 * tab[0][0] / max(1, sum(tab[0])), OR_Q4_vs_Q1=orq, p_fisher=pf, p_trend=ptr))
            # B: traits
            for tn, ty in T.items():
                for adj in (['none'] + (['APOE e4'] if ver == 'noAPOE' else [])):
                    cv = cov + (['APOE4'] if adj != 'none' else [])
                    dd = d.assign(Y=d.IID.map(pd.Series(ty.values, index=d0.IID.values))).dropna(subset=['Y'] + cv)
                    if len(dd) < 100: continue
                    fit_ = (lambda y, X: sm.Logit(y, sm.add_constant(X)).fit(disp=0)) if tn.startswith('dementia') else ols
                    m1 = fit_(dd.Y, dd[['PRS'] + cv]); m0 = fit_(dd.Y, dd[cv]); r2 = (lambda m: m.prsquared) if tn.startswith('dementia') else (lambda m: m.rsquared)
                    qq = pd.qcut(dd.PRS, 4, labels=False); e = dd[qq.isin([0, 3])].assign(Q4=(qq[qq.isin([0, 3])] == 3).astype(int)); mq = fit_(e.Y, e[['Q4'] + cv])
                    TR.append(dict(**tag, trait=tn, adjust_APOE=adj, n=len(dd), beta_per_SD=m1.params['PRS'], se=m1.bse['PRS'], p=m1.pvalues['PRS'], partial_R2=r2(m1) - r2(m0),
                                   Q4_minus_Q1_SD=mq.params['Q4'], p_Q4_Q1=mq.pvalues['Q4']))
            # C: interactions (APOE removed)
            if ver == 'noAPOE':
                for tn, ty in [kv for kv in T.items() if not kv[0].startswith('dementia')]:
                    dd = d.assign(Y=d.IID.map(pd.Series(ty.values, index=d0.IID.values))).dropna(subset=['Y'] + cov)
                    if len(dd) < 100: continue
                    dd['E4C'] = (dd.APOE4 > 0).astype(int); dd['Agec'] = dd.Age - dd.Age.mean()
                    for mod, term in [('age (per 10 y)', 'Agec'), ('APOE e4 carrier', 'E4C')] + ([('Native American ancestry (per 10%)', 'NATc')] if 'NAT' in dd and dd.NAT.notna().sum() > 500 else []):
                        de = dd.copy()
                        if term == 'NATc': de = de.dropna(subset=['NAT']); de['NATc'] = (de.NAT - de.NAT.mean()) * 10
                        if term == 'Agec': de['Agec'] = de.Agec / 10
                        de['INT'] = de.PRS * de[term]; m = ols(de.Y, de[['PRS', term, 'INT'] + [c for c in cov + ['APOE4'] if not (c == 'Age' and term == 'Agec') and not (c == 'APOE4' and term == 'E4C')]])
                        r = dict(**tag, trait=tn, modifier=mod, n=len(de), beta_PRS=m.params['PRS'], beta_interaction=m.params['INT'], se_interaction=m.bse['INT'], p_interaction=m.pvalues['INT'])
                        if term == 'E4C':
                            for k_, nm in [(0, 'noncarrier'), (1, 'carrier')]:
                                ds = de[de.E4C == k_]; ms = ols(ds.Y, ds[['PRS'] + cov]) if len(ds) > 80 else None
                                r[f'beta_{nm}'] = ms.params['PRS'] if ms is not None else np.nan; r[f'p_{nm}'] = ms.pvalues['PRS'] if ms is not None else np.nan
                        IN.append(r)
        # D: AD vs cognition PRS (difference in partial R2), E: correlations
        for ver in ['all', 'noAPOE']:
            if ('AD', ver) not in P: continue
            for cl in ['memory', 'executive', 'language']:
                if (cl, ver) not in P: continue
                for tn, ty in [kv for kv in T.items() if not kv[0].startswith('dementia')]:
                    dd = d0.assign(Y=ty.values, PA=d0.IID.map(P[('AD', ver)]), PC_=d0.IID.map(P[(cl, ver)])).dropna(subset=['Y', 'PA', 'PC_'] + cov).reset_index(drop=True)
                    def dr2(x):
                        r0 = ols(x.Y, x[cov]).rsquared; return ols(x.Y, x[['PA'] + cov]).rsquared - r0, ols(x.Y, x[['PC_'] + cov]).rsquared - r0
                    a, c_ = dr2(dd); bs = []
                    for b in range(NB):
                        i = rng.integers(0, len(dd), len(dd)); aa, cc = dr2(dd.iloc[i]); bs.append(aa - cc)
                    bs = np.array(bs); p = 2 * min((bs <= 0).mean(), (bs >= 0).mean()); p = max(p, 1 / NB)
                    CM.append(dict(method=M, set=SLAB[s], version=ver, trait=tn, cognition_prs=cl, n=len(dd), R2_AD_prs=a, R2_cognition_prs=c_, diff=a - c_, diff_lo=np.quantile(bs, 0.025), diff_hi=np.quantile(bs, 0.975), p_boot=p))
        keys = [k for k in P if k[1] == 'noAPOE']; df = pd.DataFrame({k[0]: d0.IID.map(P[k]) for k in keys})
        for i, a in enumerate(df.columns):
            for b in df.columns[i + 1:]:
                ok = df[[a, b]].dropna(); r, p = stats.pearsonr(ok[a], ok[b]); CO.append(dict(method=M, set=SLAB[s], prs_1=a, prs_2=b, n=len(ok), r=r, p=p))
def bh(df, col):
    if len(df): df['q_BH'] = multipletests(df[col].fillna(1), method='fdr_bh')[1]
    return df
A_ = bh(pd.DataFrame(AP), 'p_spearman'); T_ = bh(pd.DataFrame(TR), 'p'); I_ = bh(pd.DataFrame(IN), 'p_interaction'); C_ = bh(pd.DataFrame(CM), 'p_boot')
# F: meta across sets
MT_ = []
if len(T_):
    for k, x in T_[T_.trait.isin(['memory', 'executive', 'language', 'global']) & (T_.set != SLAB['u19_cu'])].groupby(['method', 'prs', 'version', 'adjust_APOE', 'trait']):
        if len(x) < 2: continue
        w = 1 / x.se ** 2; b = (w * x.beta_per_SD).sum() / w.sum(); se = w.sum() ** -0.5; Q = (w * (x.beta_per_SD - b) ** 2).sum(); dfq = len(x) - 1
        MT_.append(dict(zip(['method', 'prs', 'version', 'adjust_APOE', 'trait'], k), sets=len(x), N=int(x.n.sum()), beta_meta=b, se_meta=se, p_meta=2 * stats.norm.sf(abs(b / se)),
                        Q=Q, p_Q=stats.chi2.sf(Q, dfq), I2=max(0, (Q - dfq) / Q) if Q > 0 else 0, sets_list=';'.join(x.set)))
M_ = bh(pd.DataFrame(MT_), 'p_meta')
for nm, df in [('apoe', A_), ('trait', T_), ('inter', I_), ('cmp', C_), ('cor', pd.DataFrame(CO)), ('meta', M_), ('sets', pd.DataFrame(NN))]:
    df.to_csv(O + f'mm_{nm}{SFX}.tsv', sep='\t', index=False); print(nm, len(df), flush=True)
