#!/usr/bin/env python3
# External AD GWAS: Uffelmann et al. 2026 Nature (PGC-ALZ3; 23andMe removed). Raw files (read only):
#   Code/GWAS/external_sumstats/Uffelmann2026_Nature/raw/. Build GRCh37 -> matched to the HM3-common variants by chr + GRCh37
#   position + the two alleles (ref/hm3_common.tsv has pos19 and pos38), so no liftover is needed; output IDs chr:pos38:sorted alleles.
# Versions (one per test ancestry; case-control where released):
#   uffEUR    main/case_control/eur        all PGC-ALZ3 European cohorts (includes earlier PGC-ALZ / IGAP / ADSP cohorts -> overlaps ADSP, ADNI, FHS)
#   uffnewEUR new_cohorts/case_control/eur only cohorts new to PGC-ALZ3 (MVP, All of Us, Estonia, Regeneron biobanks, ...): low overlap
#   uffAFR    main/case_control/afr        African-American (identical file in new_cohorts: all AFR cohorts are new)
#   uffEAS    main/combined/eas            East Asian, cases + proxy (no case-control-only EAS file released; includes the NCGG Japanese GWAS)
#   uffAMR    excl_ukb/case_control/amr    Admixed American (only release with AMR case-control)
# Outputs prs/sst/<name>.tsv (ID chr pos38 a1 a0 beta beta_se p n_eff; per-variant Neff), SUMMARY_uffelmann.tsv. Usage: 207_uff_prep.py
import os, numpy as np, pandas as pd
R = '/path/to/project/'; U = '/path/to/home/Code/GWAS/external_sumstats/Uffelmann2026_Nature/raw/'
V = {'uffEUR': 'main/case_control/twent_case_control_eur', 'uffnewEUR': 'new_cohorts/case_control/newc_case_control_eur',
     'uffAFR': 'main/case_control/twent_case_control_afr', 'uffEAS': 'main/combined/twent_combined_eas',
     'uffAMR': 'excl_ukb/case_control/twent_xukbb_case_control_amr'}
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str, 'chr': str})
hm['key'] = hm.chr + ':' + hm.pos19.astype(str) + ':' + np.minimum(hm.a0, hm.a1) + ':' + np.maximum(hm.a0, hm.a1)
hm = hm.drop_duplicates('key', keep=False)
ACGT = set('ACGT'); rows = []
for nm, f in V.items():
    d = pd.read_csv(U + f + '_neff0.6_nsumstats1.txt.gz', sep='\t', dtype={'chromosome': str},
                    usecols=['chromosome', 'base_pair_location', 'other_allele', 'effect_allele', 'effect_allele_frequency', 'beta', 'standard_error', 'p_value', 'neff', 'n_case', 'n_control', 'rsid'])
    n0 = len(d); n_p0 = int((d.p_value == 0).sum())
    d['p_value'] = d.p_value.where(d.p_value > 0, 1e-300)  # p below double precision (APOE, ~1e-5697) is read as 0: floored at 1e-300
    d = d[d.effect_allele.isin(ACGT) & d.other_allele.isin(ACGT) & np.isfinite(d.beta) & (d.standard_error > 0) & (d.p_value > 0) & (d.p_value <= 1) & (d.neff > 0)]
    d = d[d.chromosome.isin([str(i) for i in range(1, 23)])]
    d['key'] = d.chromosome + ':' + d.base_pair_location.astype(str) + ':' + np.minimum(d.other_allele, d.effect_allele) + ':' + np.maximum(d.other_allele, d.effect_allele)
    d = d.drop_duplicates('key', keep=False)
    h = d.merge(hm[['key', 'ID', 'chr', 'pos38', 'rsid']].rename(columns={'rsid': 'rsid_hm3'}), on='key')
    rs_agree = float((h.rsid == h.rsid_hm3).mean())
    o = pd.DataFrame({'ID': h.ID, 'chr': h.chr.astype(int), 'pos38': h.pos38, 'a1': h.effect_allele, 'a0': h.other_allele, 'beta': h.beta,
                      'beta_se': h.standard_error, 'p': h.p_value, 'n_eff': h.neff})
    o.sort_values(['chr', 'pos38']).to_csv(R + f'prs/sst/{nm}.tsv', sep='\t', index=False)
    apoe = h[(h.chromosome == '19') & h.base_pair_location.isin([45411941, 45412079])]
    r = dict(name=nm, source=f, n_variants=n0, n_p_zero_floored=n_p0, n_after_qc=len(d), n_hm3=len(o), rsid_agree_hm3=round(rs_agree, 5),
             n_eff_median=int(round(o.n_eff.median())), n_eff_max=int(round(o.n_eff.max())), max_cases=int(d.n_case.max()), max_controls=int(d.n_control.max()),
             min_p=float(d.p_value.min()), n_gws=int((d.p_value < 5e-8).sum()), n_gws_hm3=int((o.p < 5e-8).sum()),
             rs429358_in_hm3_sst=bool((apoe.base_pair_location == 45411941).any()), rs7412_in_hm3_sst=bool((apoe.base_pair_location == 45412079).any()),
             lead_p_apoe_region=float(d[(d.chromosome == '19') & d.base_pair_location.between(44_400_000, 46_500_000)].p_value.min()))
    rows.append(r); print(r, flush=True)
pd.DataFrame(rows).to_csv(R + 'prs/sst/SUMMARY_uffelmann.tsv', sep='\t', index=False); print('DONE')
