#!/usr/bin/env python3
# Pan-UK Biobank (Karczewski et al. 2025 Nat Genet, GWAS Catalog PMID 40968291, 1,543 studies): picks the single-trait GWAS used here
# from the Pan-UKB phenotype manifest (ext/panukb/meta/phenotype_manifest.tsv.bgz) and writes ext/panukb/files.tsv (code, trait,
# domain, phenocode, coding, modifier, N EUR, h2 EUR, URL, md5, size). Cognitive tests of the UKB assessment centre (baseline) plus
# parental AD (family history, proxy AD). UKB has no language test at baseline, so there is no UKB language GWAS. Read only.
import pandas as pd
R = '/path/to/project/'
m = pd.read_csv(R + 'ext/panukb/meta/phenotype_manifest.tsv.bgz', sep='\t', compression='gzip', dtype=str)
W = [('ukbPAIRS', 'Pairs matching, incorrect matches (visual memory)', 'MEM', '399', None, 'irnt'),
     ('ukbPROSP', 'Prospective memory', 'MEM', '20018', None, None),
     ('ukbNUMMEM', 'Numeric memory, max digits (working memory)', 'MEM', '4282', None, None),
     ('ukbFI', 'Fluid intelligence (verbal-numerical reasoning)', 'EXF', '20016', None, 'irnt'),
     ('ukbRT', 'Reaction time (processing speed)', 'SPD', '20023', None, 'irnt'),
     ('ukbFHAD_F', 'Father had AD/dementia (proxy AD)', 'AD', '20107', '10', None),
     ('ukbFHAD_M', 'Mother had AD/dementia (proxy AD)', 'AD', '20110', '10', None)]
rows = []
for code, lab, dom, pc, cd, mod in W:
    k = (m.phenocode == pc) & ((m.coding == cd) if cd else m.coding.isna()) & ((m.modifier == mod) if mod else m.modifier.isna())
    r = m[k]; assert len(r) == 1, (code, len(r)); r = r.iloc[0]
    url = r.aws_path.replace('s3://pan-ukb-us-east-1/', 'https://pan-ukb-us-east-1.s3.amazonaws.com/')
    rows.append(dict(code=code, trait=lab, domain=dom, phenocode=pc, coding=cd or '', modifier=mod or '', description=r.description, trait_type=r.trait_type,
                     pops=r.pops, n_EUR=r.n_cases_EUR, n_controls_EUR=r.n_controls_EUR, h2_EUR=r.sldsc_25bin_h2_observed_EUR,
                     n_AFR=r.n_cases_AFR, n_AMR=r.n_cases_AMR, n_EAS=r.n_cases_EAS, url=url, md5=r.md5_hex, size=r.size_in_bytes, file=r.filename))
d = pd.DataFrame(rows); d.to_csv(R + 'ext/panukb/files.tsv', sep='\t', index=False); print(d.drop(columns=['url', 'md5']).to_string())
