#!/usr/bin/env python3
# 290: full-ADSP (Set A + Set B) training sets for every ancestry: data/fa/fa{g}_{ad,cog}.{keep,pheno,agesex}
# g in NHW, NHB, Hispanic, Asian. Candidates = union of Set A (data/final/adsp_setA.pheno), Set B (data/final/adsp_setB.tsv) and the
# ADSP AD-GWAS sample (data/final/adsp_adgwas.pheno). AD/Age/Sex: Set B row, else ADSP case/control file; ancestry: Set B, Set A, else
# case/control race/ethnicity (rule of 95a_anc_sets.py). AD: age rule cases >= 60, controls >= 65, 90+ = 91. Cognition: PHC MEM/EXF/LAN
# (Set A pheno; Set B from data/groups/adsp_*_test.tsv) with age/sex at the cognition visit. Usage: 290_fa_sets.py [final]
# final: remove ADSP people related (KING >= 0.177) to anyone in any external test cohort (c7/adni/king/king_adsp.tsv for ADNI,
# data/fa/king/king_<cohort>.tsv from 291_fa_king.py).
import sys, os, glob, numpy as np, pandas as pd
R = '/path/to/project/'; F = R + 'data/final/'; D = '/path/to/data/ADSP/'; O = R + 'data/fa/'; os.makedirs(O, exist_ok=True)
FINAL = len(sys.argv) > 1 and sys.argv[1] == 'final'
def age91(s):
    s = s.astype(str).str.strip(); return pd.to_numeric(s.where(~s.str.fullmatch(r'90\+'), '91'), errors='coerce').clip(upper=91)
def anc(race, eth):
    if eth == 'Hispanic': return 'Hispanic'
    if eth != 'NonHispanic': return 'Unknown'
    return {'White': 'NHW', 'Black': 'NHB', 'Asian': 'Asian'}.get(race, 'Other')
sm = pd.read_csv(D + 'SampleManifest_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str)[['SUBJID', 'SampleID']].drop_duplicates('SampleID').rename(columns={'SampleID': 'IID'})
cc = pd.read_csv(D + 'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv', low_memory=False, dtype=str).drop_duplicates('IID')
cc = pd.DataFrame({'SUBJID': cc.IID, 'AD_cc': pd.to_numeric(cc.AD, errors='coerce'), 'Age_cc': age91(cc.Age), 'Female_cc': pd.to_numeric(cc.Sex, errors='coerce'),
                   'Anc_cc': [anc(r, e) for r, e in zip(pd.to_numeric(cc.Race, errors='coerce').map({5: 'White', 4: 'Black', 2: 'Asian', 1: 'AIAN', 3: 'NHPI', 6: 'Other'}),
                                                       pd.to_numeric(cc.Ethnicity, errors='coerce').map({1: 'Hispanic', 0: 'NonHispanic'}))]})
B = pd.read_csv(F + 'adsp_setB.tsv', sep='\t', dtype=str)
A = pd.read_csv(F + 'adsp_setA.pheno', sep='\t', dtype=str).merge(pd.read_csv(F + 'adsp_setA_ancestry.tsv', sep='\t', dtype=str), on='IID')
G = pd.read_csv(F + 'adsp_adgwas.pheno', sep='\t', dtype=str)
psam = set(pd.read_csv(R + 'geno/adsp/all_pruned.psam', sep='\t', dtype=str).iloc[:, 0])
rel = set()
if FINAL:
    rel |= set(pd.read_csv(R + 'c7/adni/king/king_adsp.tsv', sep='\t', dtype=str).OTHER_IID)
    for f in glob.glob(O + 'king/king_*.tsv'): rel |= set(pd.read_csv(f, sep='\t', dtype=str).ADSP_IID)
log = [f'final={FINAL} related-to-test ADSP people excluded: {len(rel)}']
# ---- AD
ids = pd.DataFrame({'IID': sorted(set(B.IID) | set(A.IID) | set(G.IID))}).merge(sm, on='IID', how='left').merge(cc, on='SUBJID', how='left')
x = ids.merge(B.rename(columns={'AD': 'AD_b', 'Age': 'Age_b', 'Female': 'Female_b', 'Ancestry': 'Anc_b'})[['IID', 'AD_b', 'Age_b', 'Female_b', 'Anc_b']], on='IID', how='left')
x = x.merge(A[['IID', 'Ancestry']].rename(columns={'Ancestry': 'Anc_a'}), on='IID', how='left')
x['AD'] = pd.to_numeric(x.AD_b, errors='coerce').fillna(x.AD_cc); x['Age'] = age91(x.Age_b).fillna(x.Age_cc); x['Female'] = pd.to_numeric(x.Female_b, errors='coerce').fillna(x.Female_cc)
x['Anc'] = x.Anc_b.fillna(x.Anc_a).fillna(x.Anc_cc)
x['src'] = np.where(x.IID.isin(set(B.IID)), 'SetB', np.where(x.IID.isin(set(A.IID)), 'SetA', 'ADgwas_only'))
x = x[x.AD.isin([0, 1]) & x.Female.notna() & x.Age.notna() & x.IID.isin(psam)]
x = x[((x.AD == 1) & (x.Age >= 60)) | ((x.AD == 0) & (x.Age >= 65))]
# ---- cognition (PHC, latest visit)
cgB = pd.concat([pd.read_csv(f, sep='\t', dtype=str) for f in glob.glob(R + 'data/groups/adsp_*_test.tsv')]).drop_duplicates('IID')
cgB = pd.DataFrame({'IID': cgB.IID, 'MEM': cgB.PHC_MEM, 'EXF': cgB.PHC_EXF, 'LAN': cgB.PHC_LAN, 'Age': age91(cgB.PHC_Age_Cognition), 'Female': pd.to_numeric(cgB.Female, errors='coerce')})
cl = pd.read_csv(R + 'data/adsp/adsp_cog_latest.tsv', sep='\t', dtype={'SUBJID': str})
cl = pd.DataFrame({'SUBJID': cl.SUBJID, 'Age': age91(cl.Age), 'Female': pd.to_numeric(cl.Sex, errors='coerce').map({1: 0, 2: 1})}).drop_duplicates('SUBJID')
cA = A.merge(sm, on='IID', how='left').merge(cl, on='SUBJID', how='left')[['IID', 'MEM', 'EXF', 'LAN', 'Age', 'Female']]
cg = pd.concat([cA, cgB[~cgB.IID.isin(set(cA.IID))]], ignore_index=True)
for t in ['MEM', 'EXF', 'LAN']: cg[t] = pd.to_numeric(cg[t], errors='coerce')
anc_map = pd.concat([B[['IID', 'Ancestry']], A[['IID', 'Ancestry']]]).drop_duplicates('IID')
cg = cg.merge(anc_map, on='IID', how='left'); cg['src'] = np.where(cg.IID.isin(set(A.IID)), 'SetA', 'SetB')
cg = cg[cg[['MEM', 'EXF', 'LAN']].notna().any(axis=1) & cg.Age.notna() & cg.Female.notna() & cg.IID.isin(psam)]
summ = []
for g in ['NHW', 'NHB', 'Hispanic', 'Asian']:
    for kind, d in [('ad', x[x.Anc == g]), ('cog', cg[cg.Ancestry == g])]:
        n0 = len(d); d = d[~d.IID.isin(rel)].drop_duplicates('IID').copy(); d['FID'] = d.IID; nm = f'fa{g}_{kind}'
        d[['FID', 'IID']].to_csv(O + nm + '.keep', sep='\t', index=False, header=False)
        d[['FID', 'IID', 'Age', 'Female']].to_csv(O + nm + '.agesex', sep='\t', index=False)
        if kind == 'ad': d.assign(AD=(d.AD + 1).astype(int))[['FID', 'IID', 'AD']].to_csv(O + nm + '.pheno', sep='\t', index=False)
        else: d[['FID', 'IID', 'MEM', 'EXF', 'LAN']].to_csv(O + nm + '.pheno', sep='\t', index=False, na_rep='NA')
        r = dict(set=nm, candidates=n0, removed_related=n0 - len(d), N=len(d), by_source=d.src.value_counts().to_dict())
        if kind == 'ad': r.update(cases=int(d.AD.sum()), controls=int((d.AD == 0).sum()))
        else: r.update({t: int(d[t].notna().sum()) for t in ['MEM', 'EXF', 'LAN']})
        summ.append(r); log.append(str(r))
pd.DataFrame(summ).to_csv(O + 'sets_summary.tsv', sep='\t', index=False)
open(O + 'sets.log', 'w').write('\n'.join(log) + '\n'); print('\n'.join(log))
