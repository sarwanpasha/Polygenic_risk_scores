#!/usr/bin/env python3
# Pan-UKB single-trait GWAS (224_panukb_list.py / 224_dl_panukb.sh; ext/panukb/raw, read only) -> HM3 summary statistics
# prs/sst/<code>.tsv (ID chr pos38 a1 a0 beta beta_se p n_eff), European (EUR) columns. GRCh37 -> matched to ref/hm3_common.tsv by
# chr + GRCh37 position + the two alleles (as 207_uff_prep.py). Effect allele = alt. Variants flagged low_confidence_EUR dropped.
# n_eff: continuous traits N EUR of the manifest (Pan-UKB gives no per-variant N); parental AD (binary) 4 / (1/cases + 1/controls).
# UK Biobank shares no people with ADSP, FHS, WHI, MESA, ADNI or GAPP (UK recruitment), so these are leakage-free for every test set.
# Usage: 225_panukb_prep.py CODE (one array task per trait); summary row -> prs/sst/SUMMARY_panukb_<CODE>.tsv
import sys, numpy as np, pandas as pd
R = '/path/to/project/'; code = sys.argv[1]
F = pd.read_csv(R + 'ext/panukb/files.tsv', sep='\t', dtype=str).set_index('code').loc[code]
binary = F.trait_type != 'continuous'
if binary: nca, nco = float(F.n_EUR), float(F.n_controls_EUR); neff = 4 / (1 / nca + 1 / nco)
else: neff = float(F.n_EUR)
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str, 'chr': str})
hm['key'] = hm.chr + ':' + hm.pos19.astype(str) + ':' + np.minimum(hm.a0, hm.a1) + ':' + np.maximum(hm.a0, hm.a1)
hm = hm.drop_duplicates('key', keep=False)[['key', 'ID', 'chr', 'pos38']]
afc = 'af_controls_EUR' if binary else 'af_EUR'
cols = ['chr', 'pos', 'ref', 'alt', afc, 'beta_EUR', 'se_EUR', 'neglog10_pval_EUR', 'low_confidence_EUR']
ACGT = set('ACGT'); L = []; n0 = n_lc = n_na = 0
for d in pd.read_csv(R + 'ext/panukb/raw/' + F.file, sep='\t', usecols=cols, dtype={'chr': str, 'low_confidence_EUR': str}, compression='gzip', chunksize=2_000_000):
    n0 += len(d); d = d[d.chr.isin([str(i) for i in range(1, 23)])]
    na = d.beta_EUR.isna() | d.se_EUR.isna() | d.neglog10_pval_EUR.isna(); n_na += int(na.sum()); d = d[~na]
    lc = d.low_confidence_EUR.str.lower() == 'true'; n_lc += int(lc.sum()); d = d[~lc]
    d = d[d.ref.isin(ACGT) & d.alt.isin(ACGT) & (d.se_EUR > 0) & np.isfinite(d.beta_EUR)]
    d['key'] = d.chr + ':' + d.pos.astype(str) + ':' + np.minimum(d.ref, d.alt) + ':' + np.maximum(d.ref, d.alt)
    L.append(d.merge(hm, on='key', suffixes=('', '_h')))
h = pd.concat(L).drop_duplicates('key', keep=False)
p = np.power(10.0, -h.neglog10_pval_EUR.values); p = np.where(p > 0, p, 1e-300)
o = pd.DataFrame({'ID': h.ID.values, 'chr': h.chr_h.astype(int).values, 'pos38': h.pos38.values, 'a1': h.alt.values, 'a0': h.ref.values,
                  'beta': h.beta_EUR.values, 'beta_se': h.se_EUR.values, 'p': p, 'n_eff': neff})
o.sort_values(['chr', 'pos38']).to_csv(R + f'prs/sst/{code}.tsv', sep='\t', index=False)
apoe = h[(h.chr == '19') & h.pos.between(44_400_000, 46_500_000)]
r = dict(name=code, trait=F.trait, domain=F.domain, file=F.file, binary=binary, n_variants=n0, n_na_eur=n_na, n_low_conf=n_lc, n_hm3=len(o),
         n_eff=round(neff, 1), min_p=float(o.p.min()), n_gws_hm3=int((o.p < 5e-8).sum()), lead_p_apoe_region_hm3=float(np.power(10.0, -apoe.neglog10_pval_EUR.max())) if len(apoe) else np.nan,
         h2_EUR_panukb=F.h2_EUR, mean_chi2=float(((o.beta / o.beta_se) ** 2).mean()))
pd.DataFrame([r]).to_csv(R + f'prs/sst/SUMMARY_panukb_{code}.tsv', sep='\t', index=False); print(r, flush=True)
