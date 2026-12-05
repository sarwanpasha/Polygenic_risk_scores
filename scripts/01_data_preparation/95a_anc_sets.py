#!/usr/bin/env python3
# Ancestry-matched PRSice-2 analysis, step 1: training sets per ancestry (reads final analysis sets; writes data/anc/ only).
#  *_disj : ADSP training people NOT in ADSP Set B (disjoint from the within-ADSP test set)
#  *_full : all ADSP people of that ancestry (used only when testing in U19, so no overlap)
# Ancestry: Set A from PHC race/ethnicity (adsp_setA_ancestry.tsv); AD-GWAS sample from the ADSP case/control file
# race/ethnicity with the same rule as 01_make_pheno.py (Hispanic; else NHW/NHB/Asian among non-Hispanic).
import pandas as pd, numpy as np, os
R = '/path/to/project/'; F = R + 'data/final/'; D = '/path/to/data/ADSP/'
O = R + 'data/anc/'; os.makedirs(O, exist_ok=True)
def anc(race, eth):
    if eth == 'Hispanic': return 'Hispanic'
    if eth != 'NonHispanic': return 'Unknown'
    return {'White': 'NHW', 'Black': 'NHB', 'Asian': 'Asian'}.get(race, 'Other')
B = set(pd.read_csv(F + 'adsp_setB.tsv', sep='\t', dtype=str).IID)
A = pd.read_csv(F + 'adsp_setA.pheno', sep='\t', dtype=str).merge(pd.read_csv(F + 'adsp_setA_ancestry.tsv', sep='\t', dtype=str), on='IID')
G = pd.read_csv(F + 'adsp_adgwas.pheno', sep='\t', dtype=str)
sm = pd.read_csv(D + 'SampleManifest_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str)[['SUBJID', 'SampleID']]
cc = pd.read_csv(D + 'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str).drop_duplicates('IID')
cc['Race_cc'] = pd.to_numeric(cc.Race, errors='coerce').map({5: 'White', 4: 'Black', 2: 'Asian', 1: 'AIAN', 3: 'NHPI', 6: 'Other'})
cc['Eth_cc'] = pd.to_numeric(cc.Ethnicity, errors='coerce').map({1: 'Hispanic', 0: 'NonHispanic'})
cc['Ancestry'] = [anc(r, e) for r, e in zip(cc.Race_cc, cc.Eth_cc)]
G = G.merge(sm.rename(columns={'SampleID': 'IID'}), on='IID', how='left').merge(cc[['IID', 'Ancestry']].rename(columns={'IID': 'SUBJID'}), on='SUBJID', how='left')
rows = []
def write(df, name, cols):
    df = df.drop_duplicates('IID')
    df[['FID', 'IID'] + cols].to_csv(O + name + '.pheno', sep='\t', index=False, na_rep='NA')
    df[['FID', 'IID']].to_csv(O + name + '.keep', sep='\t', index=False, header=False)
    r = dict(set=name, N=len(df))
    if 'AD' in cols: r.update(cases=int((df.AD == '2').sum()), controls=int((df.AD == '1').sum()))
    else: r.update({c: int(df[c].notna().sum()) for c in cols})
    rows.append(r); print(r, flush=True)
for g in ['NHW', 'Hispanic', 'Asian']:
    a = A[A.Ancestry == g]; ad = G[G.Ancestry == g]
    write(a[~a.IID.isin(B)], f'adsp{g}_cog_disj', ['MEM', 'EXF', 'LAN'])
    write(ad[~ad.IID.isin(B)], f'adsp{g}_ad_disj', ['AD'])
write(A[A.Ancestry == 'Hispanic'], 'adspHispanic_cog_full', ['MEM', 'EXF', 'LAN'])
write(G[G.Ancestry == 'Hispanic'], 'adspHispanic_ad_full', ['AD'])
print('AD-GWAS ancestry counts', G.Ancestry.value_counts(dropna=False).to_dict())
Bt = pd.read_csv(F + 'adsp_setB.tsv', sep='\t', dtype=str)
print('Set B test sizes', {g: (int((Bt.Ancestry == g).sum()), int(((Bt.Ancestry == g) & (Bt.AD == '1')).sum())) for g in ['NHW', 'Hispanic', 'Asian']})
pd.DataFrame(rows).to_csv(O + 'SETS.tsv', sep='\t', index=False)
print('DONE')
