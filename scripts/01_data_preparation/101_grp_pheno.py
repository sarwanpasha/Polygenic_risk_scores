#!/usr/bin/env python3
# Ancestry groups from the ORIGINAL ADSP R5 phenotype files (read only) -> data/groups/
#  1) adsp_<G>_original_merged.tsv : NHW-style merge (one row per person, original columns of both files, no extra columns)
#  2) adsp_<G>_test.tsv            : analysis (test) file: AD 0/1, WGS in the QC'd R5 release, our filters
#                                    (cases Age >= 60, controls Age >= 65; '90+' -> 91), one WGS sample per person
#  3) adsp_CH_cog_train.tsv        : ADSP Caribbean Hispanic cognition training set (tested only in U19)
# Groups (AD-file Race/Ethnicity codes; cognition-file PHC_Race/PHC_Ethnicity for people not in the AD file):
#  NHW White non-Hispanic | NHA Asian non-Hispanic | NHB Black non-Hispanic | HB Black Hispanic |
#  CH Hispanic in a Caribbean-Hispanic cohort (EFIGA, WHICAP, PR1066, PRADI, CuAADI, NOMAS; AD-file Cohort, so AD-file people only)
import pandas as pd, numpy as np, os
D = '/path/to/data/ADSP/'; R = '/path/to/project/'
FAM = '/path/to/data/plink_merged/chr22_merged.fam'
O = R + 'data/groups/'; os.makedirs(O, exist_ok=True)
CH_COHORTS = ['Estudio Familiar de la Influencia Genetica en Alzheimer (EFIGA)', 'Washington Heights-Inwood Columbia Aging Project (WHICAP)',
              'Puerto Rican 10/66 Study (PR1066)', 'Puerto Rican Alzheimer\'s Disease Initiative (PRADI)',
              'Cuban American Alzheimer\'s Disease Initiative (CuAADI)', 'Northern Manhattan Study (NOMAS)']
ad = pd.read_csv(D + 'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv', dtype=str, keep_default_na=False, na_values=['']).drop_duplicates('IID')
cg = pd.read_csv(D + 'ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv', dtype=str, keep_default_na=False, na_values=[''])
num = lambda s: pd.to_numeric(s.astype(str).str.strip().str.replace('90+', '91', regex=False), errors='coerce')
cg['_v'] = num(cg.PHC_Visit); cg['_a'] = num(cg.PHC_Age_Cognition); cg = cg.sort_values(['SUBJID', '_v', '_a'])
ai = ad.set_index('IID'); st = pd.to_numeric(ai.AD, errors='coerce'); onset = num(ai.Age)
def pick(g, a, sid):          # same visit rule as Set B: cases first AD-dementia visit (else closest to onset), others latest
    if a == 1:
        c = g[pd.to_numeric(g.PHC_Diagnosis, errors='coerce') == 3]
        if len(c): return c.iloc[0]
        if pd.notna(onset.get(sid, np.nan)) and g._a.notna().any(): return g.iloc[(g._a - onset[sid]).abs().argsort().iloc[0]]
    return g.iloc[-1]
C = pd.DataFrame([pick(g, st.get(s, np.nan), s) for s, g in cg.groupby('SUBJID', sort=False)])
latest = cg.groupby('SUBJID', sort=False).tail(1).set_index('SUBJID')
M = ad.merge(C.drop(columns=['_v', '_a']), left_on='IID', right_on='SUBJID', how='outer')
n_ = lambda c: pd.to_numeric(M[c], errors='coerce')
r = np.where(M.IID.notna(), n_('Race'), n_('PHC_Race').map({1: 1, 2: 2, 3: 4, 4: 3, 5: 5, 6: 6}))   # PHC race recoded to AD-file codes
e = np.where(M.IID.notna(), n_('Ethnicity'), n_('PHC_Ethnicity').map({1: 1, 2: 0}))
G = {'NHW': (r == 5) & (e == 0), 'NHA': (r == 2) & (e == 0), 'NHB': (r == 4) & (e == 0), 'HB': (r == 4) & (e == 1),
     'CH': (e == 1) & M.Cohort.isin(CH_COHORTS).values}
# WGS sample per person (QC'd R5 release), minus the ADSP samples that overlap U19
sm = pd.read_csv(D + 'SampleManifest_DS_2024.11.22_ALL.csv', dtype=str, low_memory=False)[['SUBJID', 'SampleID']]
fam = set(pd.read_csv(FAM, sep=r'\s+', header=None, dtype=str)[1])
drop = set(open(R + 'data/final/overlap_adsp_ids_removed.txt').read().split())
w = sm[sm.SampleID.isin(fam) & ~sm.SampleID.isin(drop)].sort_values('SampleID').drop_duplicates('SUBJID')
WGS = dict(zip(w.SUBJID, w.SampleID))
log = []
for g, mask in G.items():
    X = M[mask]
    if g != 'NHW': X.to_csv(O + f'adsp_{g}_original_merged.tsv', sep='\t', index=False, na_rep='NA')
    T = pd.DataFrame({'SUBJID': X.IID, 'Cohort': X.Cohort, 'AD': pd.to_numeric(X.AD, errors='coerce'), 'Age': num(X.Age),
                      'Female': pd.to_numeric(X.Sex, errors='coerce').map({1: 1.0, 0: 0.0}), 'Education': pd.to_numeric(X.PHC_Education, errors='coerce'),
                      'PHC_Visit': X.PHC_Visit, 'PHC_Age_Cognition': X.PHC_Age_Cognition, 'PHC_Diagnosis': X.PHC_Diagnosis,
                      'PHC_MEM': X.PHC_MEM, 'PHC_EXF': X.PHC_EXF, 'PHC_LAN': X.PHC_LAN})
    T['IID'] = T.SUBJID.map(WGS)
    n0 = len(T); T = T[T.AD.isin([0, 1]) & T.IID.notna()]; n1 = len(T)
    T = T[((T.AD == 1) & (T.Age >= 60)) | ((T.AD == 0) & (T.Age >= 65))].copy()
    T['AD'] = T.AD.astype(int)
    T = T[['IID'] + [c for c in T.columns if c != 'IID']]
    T.to_csv(O + f'adsp_{g}_test.tsv', sep='\t', index=False, na_rep='NA')
    T[['IID', 'IID']].to_csv(O + f'adsp_{g}_test.keep', sep='\t', index=False, header=False)
    log.append(dict(group=g, people=n0, AD01_with_WGS=n1, test_N=len(T), cases=int(T.AD.sum()), controls=int((T.AD == 0).sum()),
                    with_Education=int(T.Education.notna().sum())))
    print(log[-1], flush=True)
# ADSP Caribbean Hispanic cognition training set (latest visit, Set A age rule), WGS, any AD status
X = M[G['CH']]; L = latest.reindex(X.IID.dropna())
L = L[L[['PHC_MEM', 'PHC_EXF', 'PHC_LAN']].notna().any(axis=1)].copy()
L['IID'] = L.index.map(WGS); L = L[L.IID.notna()]
dx3 = pd.to_numeric(L.PHC_Diagnosis, errors='coerce') == 3
L = L[(dx3 & (L._a >= 60)) | (~dx3 & (L._a >= 65))]
A = pd.DataFrame({'FID': L.IID, 'IID': L.IID, 'MEM': pd.to_numeric(L.PHC_MEM, errors='coerce'), 'EXF': pd.to_numeric(L.PHC_EXF, errors='coerce'),
                  'LAN': pd.to_numeric(L.PHC_LAN, errors='coerce')})
A.to_csv(O + 'adsp_CH_cog_train.pheno', sep='\t', index=False, na_rep='NA'); A[['FID', 'IID']].to_csv(O + 'adsp_CH_cog_train.keep', sep='\t', index=False, header=False)
Tch = pd.read_csv(O + 'adsp_CH_test.tsv', sep='\t', dtype={'IID': str})
pd.DataFrame({'FID': Tch.IID, 'IID': Tch.IID, 'AD': Tch.AD + 1}).to_csv(O + 'adsp_CH_ad_train.pheno', sep='\t', index=False)
log.append(dict(group='CH_cog_train', test_N=len(A), MEM=int(A.MEM.notna().sum()), EXF=int(A.EXF.notna().sum()), LAN=int(A.LAN.notna().sum())))
print(log[-1])
keys = set()
for g in G: keys |= set(pd.read_csv(O + f'adsp_{g}_test.tsv', sep='\t', dtype={'IID': str}).IID)
keys |= set(A.IID)
pd.DataFrame({'a': sorted(keys), 'b': sorted(keys)}).to_csv(O + 'union.keep', sep='\t', index=False, header=False)
pd.DataFrame(log).to_csv(O + 'GROUPS.tsv', sep='\t', index=False)
print('union', len(keys)); print('DONE')
