#!/usr/bin/env python3
# 249a: Age + sex covariates for the NON-White ADSP training GWAS (Hispanic, Asian; all data/anc sets except adspNHW_*), same rules as
# 239_adspNHW_agesex_covar.py: cognition sets = Age / Sex at the latest cognition visit (data/adsp/adsp_cog_latest.tsv); AD sets = Age / Sex of
# the ADSP case/control phenotype file. Age 90+ = 91; Female = 1 for women. Read only on sources; writes <set>.agesex.covar + a check table.
import pandas as pd, numpy as np
R = '/path/to/project/'; D = '/path/to/data/ADSP/'
def age91(s):
    s = s.astype(str).str.strip()
    return pd.to_numeric(s.where(~s.str.fullmatch(r'90\+'), '91'), errors='coerce')
sm = pd.read_csv(D + 'SampleManifest_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str)[['SUBJID', 'SampleID']].drop_duplicates('SampleID')
cc = pd.read_csv(D + 'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str).drop_duplicates('IID')
cc = pd.DataFrame({'SUBJID': cc.IID, 'Age': age91(cc.Age), 'Female': pd.to_numeric(cc.Sex, errors='coerce').map({0: 0, 1: 1})})
cg = pd.read_csv(R + 'data/adsp/adsp_cog_latest.tsv', sep='\t', dtype={'SUBJID': str})
cg = pd.DataFrame({'SUBJID': cg.SUBJID, 'Age': pd.to_numeric(cg.Age, errors='coerce'), 'Female': pd.to_numeric(cg.Sex, errors='coerce').map({1: 0, 2: 1})}).drop_duplicates('SUBJID')
S = pd.read_csv(R + 'data/anc/SETS.tsv', sep='\t'); S = S[~S.set.str.startswith('adspNHW')]
rows = []
for s in S.set:
    d = R + 'data/anc/'; src, y = (cc, 'AD') if '_ad_' in s else (cg, None)
    pc = pd.read_csv(d + s + '.pca.eigenvec', sep='\t', dtype=str).rename(columns={'#FID': 'FID'})
    ph = pd.read_csv(d + s + '.pheno', sep='\t', dtype=str)
    x = pc.merge(sm.rename(columns={'SampleID': 'IID'}), on='IID', how='left').merge(src, on='SUBJID', how='left')
    if len(x) != len(pc): raise SystemExit('row count changed ' + s)
    x[['FID', 'IID', 'Age', 'Female'] + [f'PC{i}' for i in range(1, 11)]].rename(columns={'FID': '#FID'}).to_csv(d + s + '.agesex.covar', sep='\t', index=False, na_rep='NA')
    r = dict(set=s, n_pcs=len(pc), n_pheno=len(ph), no_subjid=int(x.SUBJID.isna().sum()), age_missing=int(x.Age.isna().sum()), sex_missing=int(x.Female.isna().sum()),
             age_mean=round(x.Age.mean(), 2), age_sd=round(x.Age.std(), 2), age_min=x.Age.min(), age_max=x.Age.max(), female_pct=round(100 * x.Female.mean(), 1))
    if y:
        z = x.merge(ph[['IID', y]], on='IID'); c = z[y] == '2'
        r.update(cases=int(c.sum()), age_cases=round(z.Age[c].mean(), 2), age_controls=round(z.Age[~c].mean(), 2), cases_lt60=int((z.Age[c] < 60).sum()), controls_lt65=int((z.Age[~c] < 65).sum()))
    rows.append(r)
t = pd.DataFrame(rows); t.to_csv(R + 'results/checks/nonW_agesex_covar.tsv', sep='\t', index=False); print(t.to_string())
