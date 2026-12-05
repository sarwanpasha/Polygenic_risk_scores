#!/usr/bin/env python3
# Fractional MetaSubtract. The overlap re-check (232_overlap_lf.R) showed that subtracting the WHOLE test-set GWAS over-corrects: the LDSC
# cross-trait intercept went from +0.03..+0.15 to -0.13..-0.22, because only part of each test set is inside the external meta-analysis
# (LDSC: ~20% of ADSP for Uffelmann, ~40% for Bellenguez 2026). Here a fraction f of the test-set GWAS information is subtracted:
#   w = w_m - f w_t, beta = (w_m beta_m - f w_t beta_t) / w, se = 1/sqrt(w), n_eff = n_eff_m - f n_eff_t
# f from the two intercepts of the test-set GWAS (I0 original, I1 full subtraction; intercept ~ linear in f): f = I0 / (I0 - I1), in [0, 1];
# f = 0 when the original overlap is not significant (p >= 0.05; e.g. Uffelmann vs FHS), i.e. the file is the original GWAS.
# Expected-leakage logic: overlapping people keep (1 - f) of their leak, the others get -f, so the total PRS-phenotype bias is ~0.
# Previous (full-subtraction) outputs moved to archive/lf_full/ (same relative paths); previous re-check kept as results/checks/overlap_ldsc_lf_full.tsv.
import os, glob, shutil, numpy as np, pandas as pd
from scipy.stats import norm
R = '/path/to/project/'; C = R + 'c7/'; AR = R + 'archive/lf_full/'
ov = R + 'results/checks/overlap_ldsc_lf.tsv'; ovf = R + 'results/checks/overlap_ldsc_lf_full.tsv'
if not os.path.exists(ovf): shutil.copy2(ov, ovf)
O = pd.read_csv(ovf, sep='\t')
# archive full-subtraction outputs
n_mv = 0
for d in ['prs/c7', 'results/c7', 'results/c7np']:
    for p in glob.glob(R + d + '/*/lf_*') + glob.glob(R + d + '/lf_*'):
        q = AR + p[len(R):]; os.makedirs(os.path.dirname(q), exist_ok=True); shutil.move(p, q); n_mv += 1
for p in glob.glob(R + 'prs/sst/lf_*.tsv'):
    q = AR + p[len(R):]; os.makedirs(os.path.dirname(q), exist_ok=True); shutil.move(p, q); n_mv += 1
print('archived', n_mv, 'paths to', AR, flush=True)
rows = []
for t in ['adspNHW', 'fhsNHW', 'adniNHW']:
    g = pd.read_csv(C + f'xsub/gwas_{t}.AD.glm.logistic.hybrid', sep='\t'); g = g[(g.ERRCODE == '.') & (g['LOG(OR)_SE'] > 0)]
    ph = pd.read_csv(C + f'xsub/{t}.pheno', sep='\t'); neff_t = 4 / (1 / (ph.AD == 2).sum() + 1 / (ph.AD == 1).sum())
    g = g[['ID', 'A1', 'OR', 'LOG(OR)_SE']].rename(columns={'A1': 'A1t'}); g['bt'] = np.log(g.OR); g['st'] = g['LOG(OR)_SE']
    for L in ['uffEUR', 'bl26main', 'bl26noproxy', 'bl26nobb']:
        q = O[(O.ours == f'x_{t}') & (O.gwas == L)].set_index('version')
        I0, p0, I1 = float(q.loc['original', 'estimate']), float(q.loc['original', 'p']), float(q.loc['subtracted', 'estimate'])
        f = float(np.clip(I0 / (I0 - I1), 0, 1)) if (p0 < 0.05 and I0 > 0 and I0 > I1) else 0.0
        m = pd.read_csv(R + f'prs/sst/{L}.tsv', sep='\t', dtype={'ID': str})
        d = m.merge(g[['ID', 'A1t', 'bt', 'st']], on='ID', how='left'); has = d.bt.notna() & (f > 0)
        bt = np.where(d.A1t == d.a1, d.bt, -d.bt); wm = 1 / d.beta_se ** 2; wt = np.where(has, f / d.st ** 2, 0.0); w = wm - wt
        bad = has & (w <= 0.05 * wm)
        nb = np.where(has, (wm * d.beta - wt * np.nan_to_num(bt)) / w, d.beta); ns = np.where(has, 1 / np.sqrt(np.where(w > 0, w, np.nan)), d.beta_se)
        o = d[['ID', 'chr', 'pos38', 'a1', 'a0']].copy(); o['beta'] = nb; o['beta_se'] = ns
        o['p'] = np.where(has, 2 * norm.sf(np.abs(nb / ns)), d.p); o['p'] = np.where(o.p > 0, o.p, 1e-300)
        o['n_eff'] = np.where(has, np.maximum(d.n_eff - f * neff_t, 1), d.n_eff); o = o[~bad & np.isfinite(o.beta) & np.isfinite(o.beta_se)]
        nm = f'lf_{L}_{t}'; o.to_csv(R + f'prs/sst/{nm}.tsv', sep='\t', index=False)
        rows.append(dict(name=nm, gwas=L, test=t, I_original=I0, p_original=p0, I_full_subtraction=I1, f=round(f, 4), n_test_gwas=len(ph), neff_test=round(neff_t, 1),
                         n_meta=len(m), n_out=len(o), n_dropped=int(bad.sum()), n_gws_before=int((m.p < 5e-8).sum()), n_gws_after=int((o.p < 5e-8).sum()))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(R + 'prs/sst/SUMMARY_metasubtract_frac.tsv', sep='\t', index=False); print('DONE')
