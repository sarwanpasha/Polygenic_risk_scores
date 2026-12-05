#!/usr/bin/env python3
# 337a (2026-12-04, request): ADSP African American (non-Hispanic Black) 70/30 split so that ADSP African Americans can be a held-out
# ADSP test set. Universe: data/groups/adsp_NHB_test.tsv (AD 0/1, age rule cases >= 60, controls >= 65, 90+ = 91). Stratified (AD) random
# 70/30 split, seed 42. Training AD set = the 70%. Training cognition set = ADSP NHB participants with PHC memory/executive/language
# (Set A cognition pheno + PHC columns of the test file) who are NOT in the 30% test split. Read only on sources; writes data/anc/adspNHB_*.
# Step 'sets' writes pheno/keep; step 'covar' (after PCA) writes <set>.agesex.covar (Age, Female, PC1-10; AD set: Age/Sex of the test file;
# cognition set: Age/Sex at the latest cognition visit, data/adsp/adsp_cog_latest.tsv).
import sys, numpy as np, pandas as pd
from sklearn.model_selection import train_test_split
R = '/path/to/project/'; F = R + 'data/final/'; D = '/path/to/data/ADSP/'; O = R + 'data/anc/'
step = sys.argv[1]
T = pd.read_csv(R + 'data/groups/adsp_NHB_test.tsv', sep='\t', dtype={'IID': str, 'SUBJID': str})
T['AD'] = pd.to_numeric(T.AD, errors='coerce'); T['Age'] = pd.to_numeric(T.Age, errors='coerce'); T['Age'] = T.Age.where(T.Age <= 90, 91)
T = T[T.AD.isin([0, 1]) & (((T.AD == 1) & (T.Age >= 60)) | ((T.AD == 0) & (T.Age >= 65)))].drop_duplicates('IID').reset_index(drop=True)
if step == 'sets':
    tr, te = train_test_split(T.IID.values, test_size=0.3, stratify=T.AD.values, random_state=42)
    tr, te = set(tr), set(te)
    a = T[T.IID.isin(tr)]
    pd.DataFrame({'FID': a.IID, 'IID': a.IID, 'AD': (a.AD + 1).astype(int)}).to_csv(O + 'adspNHB_ad_s70.pheno', sep='\t', index=False)
    pd.DataFrame({'FID': a.IID, 'IID': a.IID}).to_csv(O + 'adspNHB_ad_s70.keep', sep='\t', index=False, header=False)
    pd.DataFrame({'IID': sorted(te)}).to_csv(O + 'adspNHB_test_s30.ids', sep='\t', index=False, header=False)
    A = pd.read_csv(F + 'adsp_setA.pheno', sep='\t', dtype=str).merge(pd.read_csv(F + 'adsp_setA_ancestry.tsv', sep='\t', dtype=str), on='IID')
    A = A[A.Ancestry == 'NHB'][['IID', 'MEM', 'EXF', 'LAN']]
    B = T.rename(columns={'PHC_MEM': 'MEM', 'PHC_EXF': 'EXF', 'PHC_LAN': 'LAN'})[['IID', 'MEM', 'EXF', 'LAN']].astype(str)
    C = pd.concat([A, B]).replace({'nan': np.nan, 'NA': np.nan})
    for c in ['MEM', 'EXF', 'LAN']: C[c] = pd.to_numeric(C[c], errors='coerce')
    C = C[C[['MEM', 'EXF', 'LAN']].notna().any(axis=1)].drop_duplicates('IID')
    C = C[~C.IID.isin(te)]
    psam = set(pd.read_csv(R + 'geno/adsp/all_pruned.psam', sep='\t', dtype=str).iloc[:, 0])
    C = C[C.IID.isin(psam)]
    C.insert(0, 'FID', C.IID); C.to_csv(O + 'adspNHB_cog_s70.pheno', sep='\t', index=False, na_rep='NA')
    C[['FID', 'IID']].to_csv(O + 'adspNHB_cog_s70.keep', sep='\t', index=False, header=False)
    rows = [dict(set='adspNHB_ad_s70', N=len(a), cases=int((a.AD == 1).sum()), controls=int((a.AD == 0).sum())),
            dict(set='adspNHB_cog_s70', N=len(C), MEM=int(C.MEM.notna().sum()), EXF=int(C.EXF.notna().sum()), LAN=int(C.LAN.notna().sum()))]
    print(rows, 'test30', len(te), 'test cases', int(T[T.IID.isin(te)].AD.sum()), 'overlap ad-test', len(tr & te), 'overlap cog-test', len(set(C.IID) & te), flush=True)
    pd.DataFrame(rows).to_csv(O + 'SETS_adspNHB_s70.tsv', sep='\t', index=False)
elif step == 'covar':
    sm = pd.read_csv(D + 'SampleManifest_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str)[['SUBJID', 'SampleID']].drop_duplicates('SampleID')
    cg = pd.read_csv(R + 'data/adsp/adsp_cog_latest.tsv', sep='\t', dtype={'SUBJID': str})
    cg = pd.DataFrame({'SUBJID': cg.SUBJID, 'Age': pd.to_numeric(cg.Age, errors='coerce'), 'Female': pd.to_numeric(cg.Sex, errors='coerce').map({1: 0, 2: 1})}).drop_duplicates('SUBJID')
    for s in ['adspNHB_ad_s70', 'adspNHB_cog_s70']:
        pc = pd.read_csv(O + s + '.pca.eigenvec', sep='\t', dtype={'#FID': str, 'IID': str}).rename(columns={'#FID': 'FID'})
        if 'FID' not in pc: pc.insert(0, 'FID', pc.IID)
        if s.endswith('ad_s70'): cv = pd.DataFrame({'IID': T.IID, 'Age': T.Age, 'Female': pd.to_numeric(T.Female, errors='coerce')})
        else:
            cv = pd.DataFrame({'IID': pc.IID}).merge(sm.rename(columns={'SampleID': 'IID'}), on='IID', how='left').merge(cg, on='SUBJID', how='left')[['IID', 'Age', 'Female']]
        cv['Age'] = cv.Age.where(cv.Age <= 90, 91)
        m = pc.merge(cv, on='IID', how='left')
        print(s, 'N', len(m), 'missing Age', int(m.Age.isna().sum()), 'missing Female', int(m.Female.isna().sum()), flush=True)
        m = m[m.Age.notna() & m.Female.notna()]
        m.rename(columns={'FID': '#FID'})[['#FID', 'IID', 'Age', 'Female'] + [f'PC{i}' for i in range(1, 11)]].to_csv(O + s + '.agesex.covar', sep='\t', index=False)
print('DONE', step)
