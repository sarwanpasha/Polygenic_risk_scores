#!/usr/bin/env python3
# 7-cohort chapter: ADSP non-Hispanic Black training sets (same rule as 95a_anc_sets.py, which made NHW/Hispanic/Asian):
#   adspNHB_cog_disj = ADSP Set A people (cognition) of NHB ancestry NOT in ADSP Set B; adspNHB_ad_disj = AD-GWAS people of NHB
#   ancestry not in Set B. Also: AFR LD-reference sample = NHB WGS people not in the NHB test set (max 5,000).
# Writes c7/data/anc/ and c7/ldref_keep/ only.
import pandas as pd, numpy as np, os
R = '/path/to/project/'; F = R + 'data/final/'; D = '/path/to/data/ADSP/'
O = R + 'c7/data/anc/'; os.makedirs(O, exist_ok=True); os.makedirs(R + 'c7/ldref_keep', exist_ok=True)
def anc(race, eth):
    if eth == 'Hispanic': return 'Hispanic'
    if eth != 'NonHispanic': return 'Unknown'
    return {'White': 'NHW', 'Black': 'NHB', 'Asian': 'Asian'}.get(race, 'Other')
B = set(pd.read_csv(F + 'adsp_setB.tsv', sep='\t', dtype=str).IID)
A = pd.read_csv(F + 'adsp_setA.pheno', sep='\t', dtype=str).merge(pd.read_csv(F + 'adsp_setA_ancestry.tsv', sep='\t', dtype=str), on='IID')
Gd = pd.read_csv(F + 'adsp_adgwas.pheno', sep='\t', dtype=str)
sm = pd.read_csv(D + 'SampleManifest_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str)[['SUBJID', 'SampleID']]
cc = pd.read_csv(D + 'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str).drop_duplicates('IID')
cc['Race_cc'] = pd.to_numeric(cc.Race, errors='coerce').map({5: 'White', 4: 'Black', 2: 'Asian', 1: 'AIAN', 3: 'NHPI', 6: 'Other'})
cc['Eth_cc'] = pd.to_numeric(cc.Ethnicity, errors='coerce').map({1: 'Hispanic', 0: 'NonHispanic'})
cc['Ancestry'] = [anc(r, e) for r, e in zip(cc.Race_cc, cc.Eth_cc)]
Gd = Gd.merge(sm.rename(columns={'SampleID': 'IID'}), on='IID', how='left').merge(cc[['IID', 'Ancestry']].rename(columns={'IID': 'SUBJID'}), on='SUBJID', how='left')
T = set(pd.read_csv(R + 'data/groups/adsp_NHB_test.tsv', sep='\t', dtype=str).IID)
rows = []
def write(df, name, cols):
    df = df.drop_duplicates('IID'); df = df[~df.IID.isin(T)]   # also disjoint from the ADSP NHB test set
    df[['FID', 'IID'] + cols].to_csv(O + name + '.pheno', sep='\t', index=False, na_rep='NA')
    df[['FID', 'IID']].to_csv(O + name + '.keep', sep='\t', index=False, header=False)
    r = dict(set=name, N=len(df))
    if 'AD' in cols: r.update(cases=int((df.AD == '2').sum()), controls=int((df.AD == '1').sum()))
    else: r.update({c: int(pd.to_numeric(df[c], errors='coerce').notna().sum()) for c in cols})
    rows.append(r); print(r, flush=True)
a = A[A.Ancestry == 'NHB']; ad = Gd[Gd.Ancestry == 'NHB']
write(a[~a.IID.isin(B)], 'adspNHB_cog_disj', ['MEM', 'EXF', 'LAN'])
write(ad[~ad.IID.isin(B)], 'adspNHB_ad_disj', ['AD'])
pd.DataFrame(rows).to_csv(O + 'SETS_NHB.tsv', sep='\t', index=False)
# AFR LD reference sample
allnhb = set(a.IID) | set(ad.IID) | set(pd.read_csv(R + 'data/groups/adsp_NHB_original_merged.tsv', sep='\t', dtype=str).IID)
psam = pd.read_csv(R + 'geno/adsp/chr22.psam', sep='\t', dtype=str); iid = psam.columns[1] if psam.columns[0].startswith('#F') else psam.columns[0]
ok = sorted((allnhb & set(psam[iid])) - T)
rng = np.random.default_rng(1); ok = list(rng.permutation(ok)[:5000])
pd.Series(ok).to_csv(R + 'c7/ldref_keep/ldref_afr.keep', header=False, index=False)
print('AFR LD ref sample', len(ok), 'of NHB WGS not in test', len((allnhb & set(psam[iid])) - T)); print('DONE')
