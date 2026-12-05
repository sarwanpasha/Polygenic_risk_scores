#!/usr/bin/env python3
# External AD GWAS: updated Bellenguez et al. consensus meta-analysis (Nat Genet 2026, s41588-026-02583-1; medRxiv
# 10.1101/2025.10.20.25338060): ADGC, Bonn, CHARGE, EADB, EADI, FinnGen, GERAD, GR@ACE/DEGESCO, PGC-ALZ (European). It contains ADGC
# (ADNI and ADSP studies) and CHARGE (Framingham), so it overlaps our ADSP, ADNI and FHS test sets (expected; used as a check).
#   bl26main     GCST90704646  main meta-analysis (clinical + proxy cases, biobanks)
#   bl26noproxy  GCST90704647  proxy samples excluded
#   bl26nobb     GCST90704648  large biobanks excluded
# Raw GWAS-SSF files (GRCh38, 1-based; read only, ext/bellenguez2026/) -> IDs chr:pos38:sorted alleles matched to the HM3-common set
# (ref/hm3_common.tsv). n_eff = Neff_total per variant. Output prs/sst/<name>.tsv + prs/sst/SUMMARY_bellenguez2026.tsv.
import numpy as np, pandas as pd
R = '/path/to/project/'; E = R + 'ext/bellenguez2026/'
V = {'bl26main': 'GCST90704646', 'bl26noproxy': 'GCST90704647', 'bl26nobb': 'GCST90704648'}
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
ACGT = set('ACGT'); rows = []
for nm, a in V.items():
    d = pd.read_csv(E + f'{a}/{a}.tsv.gz', sep='\t', dtype={'chromosome': str},
                    usecols=['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta', 'standard_error', 'p_value', 'rs_id', 'N_cases', 'N_controls', 'Neff_total'])
    n0 = len(d); n_p0 = int((d.p_value == 0).sum()); d['p_value'] = d.p_value.where(d.p_value > 0, 1e-300)
    d = d[d.effect_allele.isin(ACGT) & d.other_allele.isin(ACGT) & np.isfinite(d.beta) & (d.standard_error > 0) & (d.p_value <= 1) & (d.Neff_total > 0)]
    d = d[d.chromosome.isin([str(i) for i in range(1, 23)])]
    d['ID'] = d.chromosome + ':' + d.base_pair_location.astype(str) + ':' + np.minimum(d.effect_allele, d.other_allele) + ':' + np.maximum(d.effect_allele, d.other_allele)
    d = d.drop_duplicates('ID', keep=False)
    h = d.merge(hm[['ID', 'chr', 'pos38', 'rsid']], on='ID')
    o = pd.DataFrame({'ID': h.ID, 'chr': h.chr.astype(int), 'pos38': h.pos38, 'a1': h.effect_allele, 'a0': h.other_allele, 'beta': h.beta,
                      'beta_se': h.standard_error, 'p': h.p_value, 'n_eff': h.Neff_total})
    o.sort_values(['chr', 'pos38']).to_csv(R + f'prs/sst/{nm}.tsv', sep='\t', index=False)
    ap = d[(d.chromosome == '19') & d.base_pair_location.isin([44908684, 44908822])]
    r = dict(name=nm, accession=a, n_variants=n0, n_p_zero_floored=n_p0, n_after_qc=len(d), n_hm3=len(o), rsid_agree_hm3=round(float((h.rs_id == h.rsid).mean()), 5),
             n_eff_median=int(round(o.n_eff.median())), n_eff_max=int(round(o.n_eff.max())), max_cases=int(d.N_cases.max()), max_controls=int(d.N_controls.max()),
             min_p=float(d.p_value.min()), n_gws=int((d.p_value < 5e-8).sum()), n_gws_hm3=int((o.p < 5e-8).sum()),
             rs429358_present=bool((ap.base_pair_location == 44908684).any()), rs7412_present=bool((ap.base_pair_location == 44908822).any()))
    rows.append(r); print(r, flush=True)
pd.DataFrame(rows).to_csv(R + 'prs/sst/SUMMARY_bellenguez2026.tsv', sep='\t', index=False); print('DONE')
