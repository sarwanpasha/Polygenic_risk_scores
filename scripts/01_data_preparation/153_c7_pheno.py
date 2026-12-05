#!/usr/bin/env python3
# 7-cohort chapter, step 2: merge per-chromosome HM3 genotypes, build training (Set A) and test (Set B) sets per cohort x ancestry,
# 10 within-set PCs, APOE e4 dosage, HM3 test genotypes. Read-only on sources; writes under c7/ only.
# Set rules (maximise non-overlapping people; a person is never in both sets):
#  FHS  (NHW): Set B = AD case/control from the dementia review (DEMRV103 0 = control, 1-4 = AD; person level); Set A = people with
#        memory/executive/language scores (vr_npd) not in Set B.
#  WHI  (NHW, NHB, Hispanic, Asian): Set A = genotyped women with a 3MSE score (WHIMS Form 39, mean over visits); Set B = AD-assessed
#        women (WHI outcome tables, AD 2 = case, 1 = control) without a 3MSE score.
#  MESA (White, Black; Hispanic 948 and Chinese 506 are < 1,000 and not used): training only, EPIMEM / EXECUTIVE / LANGUAGE.
#  GAPP (Peru, Hispanic): test only, STATUS 2 (dementia) vs 0 (cognitively normal); MCI excluded.
#  HCHS/SOL (Hispanic): training only, SEVLT 3-trial sum and SEVLT delayed recall.
# Cognitive training traits are raw scores; GWAS covariates = Age, Sex (where it varies), 10 within-set PCs.
import os, sys, glob, subprocess, numpy as np, pandas as pd
G = '/path/to/lab/'; R = G + 'project/'; C = R + 'c7/'
P2 = 'plink2'; P1 = 'plink'
for d in ['train', 'test', 'hm3geno', 'logs']: os.makedirs(C + d, exist_ok=True)
num = lambda s: pd.to_numeric(s, errors='coerce')
LOG = open(C + 'logs/153_pheno_log.txt', 'a')
def P(*a):
    s = ' '.join(map(str, a)); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
def merge(co, tag=''):
    out = C + f'geno/{co}/all{tag}'
    if not os.path.exists(out + '.bed'):
        L = C + f'geno/{co}/merge{tag}.txt'; open(L, 'w').write(''.join(C + f'geno/{co}/chr{c}{tag}\n' for c in range(1, 23)))
        run(f'{P1} --merge-list {L} --make-bed --threads 16 --memory 100000 --out {out}')
    return out
ROWS = []
def fam(bf): return pd.read_csv(bf + '.fam', sep=r'\s+', header=None, dtype=str, usecols=[0, 1], names=['FID', 'IID'])
def pca(bf, keep, out):
    run(f'{P2} --bfile {bf} --keep {keep} --maf 0.05 --geno 0.05 --indep-pairwise 200 50 0.2 --threads 16 --memory 100000 --out {out}.prune')
    run(f'{P2} --bfile {bf} --keep {keep} --extract {out}.prune.prune.in --pca 10 --threads 16 --memory 100000 --out {out}.pca')
def apoe_raw(co, f):
    """e4 dosage = rs429358 C-allele count"""
    a = pd.read_csv(f, sep=r'\s+', dtype={'IID': str}); c = [x for x in a.columns if x.startswith('19:44908684') or x.endswith('44908684_C') or '44908684' in x]
    if not c: return None
    c = c[0]; allele = c.rsplit('_', 1)[1]
    return pd.DataFrame({'IID': a.IID, 'APOE4': a[c] if allele == 'C' else 2 - a[c]})
def write_train(name, bf, d, traits, covs):
    d = d.drop_duplicates('IID'); k = C + f'train/{name}.keep'
    fm = fam(bf); d = d.drop(columns=['FID'], errors='ignore').merge(fm, on='IID'); d[['FID', 'IID']].to_csv(k, sep='\t', header=False, index=False)
    pca(bf, k, C + f'train/{name}')
    pc = pd.read_csv(C + f'train/{name}.pca.eigenvec', sep=r'\s+', dtype=str).rename(columns={'#FID': 'FID', '#IID': 'IID'})
    cv = d[['FID', 'IID'] + covs].merge(pc[['IID'] + [f'PC{i}' for i in range(1, 11)]], on='IID')
    keepc = ['FID', 'IID'] + [c for c in cv.columns if c not in ('FID', 'IID') and cv[c].nunique() > 1]
    cv = cv[keepc]
    cv.to_csv(C + f'train/{name}.covar', sep='\t', index=False, na_rep='NA')
    d[['FID', 'IID'] + traits].to_csv(C + f'train/{name}.pheno', sep='\t', index=False, na_rep='NA')
    r = dict(set=name, role='train', N=len(d), **{t: int(num(d[t]).notna().sum()) for t in traits}, covars=','.join(c for c in cv.columns if c not in ('FID', 'IID')))
    ROWS.append(r); P(r)
def write_test(name, bf, d, ap):
    d = d.drop_duplicates('IID').drop(columns=['FID'], errors='ignore').merge(fam(bf), on='IID'); k = C + f'test/{name}.keep'
    d = d[d.AD.isin([0, 1])].copy(); n0 = len(d)
    # age rule (as for ADSP / U19): cases age >= 60 (age at onset visit), controls age >= 65 (latest visit); ages > 90 coded 91
    d['Age'] = np.where(d.Age > 90, 91, d.Age)
    d = d[((d.AD == 1) & (d.Age >= 60)) | ((d.AD == 0) & (d.Age >= 65))]
    P(name, 'age filter: kept', len(d), 'of', n0)
    d[['FID', 'IID']].to_csv(k, sep='\t', header=False, index=False)
    pca(bf, k, C + f'test/{name}')
    d[['IID', 'AD', 'Age', 'Female']].to_csv(C + f'test/{name}.tsv', sep='\t', index=False)
    ap[ap.IID.isin(d.IID)].to_csv(C + f'test/{name}.apoe', sep='\t', index=False)
    run(f'{P2} --bfile {bf} --keep {k} --make-bed --threads 16 --memory 100000 --out {C}hm3geno/{name}')
    r = dict(set=name, role='test', N=len(d), cases=int((d.AD == 1).sum()), controls=int((d.AD == 0).sum()),
             age_missing=int(d.Age.isna().sum()), apoe_available=int(ap.IID.isin(d.IID).sum())); ROWS.append(r); P(r)
co_list = sys.argv[1:] or ['fhs', 'whi', 'mesa', 'gapp', 'hchs']
# ------------------------------------------------------------------ FHS
if 'fhs' in co_list:
    bf = merge('fhs'); PH = G + 'NotBackedUp/New_QC_user/Framingham/Pheno/'
    npd = pd.read_csv(PH + 'phs000007.v34.pht004374.v8.p15.c1.vr_npd_2022_a_1471s.HMB-IRB-MDS.txt', sep='\t', comment='#', dtype=str, low_memory=False)
    dem = pd.read_csv(PH + 'phs000007.v34.pht004368.v6.p15.c1.vr_demrevd_2022_a_1470s.HMB-IRB-MDS.txt', sep='\t', comment='#', dtype=str, low_memory=False)
    race = pd.read_csv(PH + 'vr_raceall_2011_a_1257s_24.csv', dtype=str)
    P('FHS RACE_CODE', race.RACE_CODE.value_counts(dropna=False).to_dict())
    nonwhite = set(race.loc[race.RACE_CODE.notna() & (race.RACE_CODE != 'EW'), 'shareid'])
    z = lambda s: (num(s) - num(s).mean()) / num(s).std()
    x = npd.copy(); x['trailsBi'] = -num(x.trailsB)
    x['MEM'] = pd.concat([z(x[c]) for c in ['LMi', 'LMd', 'VRi', 'VRd']], axis=1).mean(axis=1, skipna=True)
    x['EXF'] = pd.concat([z(x[c]) for c in ['trailsBi', 'DSB', 'FAS']], axis=1).mean(axis=1, skipna=True)
    x['LAN'] = pd.concat([z(x[c]) for c in ['BNT36', 'BNT30', 'BNT10']], axis=1).mean(axis=1, skipna=True)
    x['Age'] = num(x.age); x['Sex'] = num(x.sex); x['ex'] = num(x.examdate)
    x = x[x[['MEM', 'EXF', 'LAN']].notna().any(axis=1)].sort_values(['shareid', 'ex']).groupby('shareid').tail(1)
    x = x.rename(columns={'shareid': 'IID'})
    dem['d'] = num(dem.DEMRV103); g = dem.dropna(subset=['d']).groupby('shareid').d
    ad = pd.DataFrame({'case': g.apply(lambda v: v.between(1, 4).any()), 'ctrl': g.apply(lambda v: (v == 0).all())}).reset_index()
    ad['AD'] = np.where(ad.case, 1, np.where(ad.ctrl, 0, np.nan)); ad = ad.dropna(subset=['AD']).rename(columns={'shareid': 'IID'})
    ad['AD'] = ad.AD.astype(int)
    # Longitudinal ages. FHS dates are days since the participant's exam 1, so age at exam 1 = age - examdate/365.25 (vr_npd visits,
    # median over visits). Cases: age at the onset visit = age at exam 1 + IMPAIRMENT_DATE (first cognitive impairment; DEMRV dementia
    # onset date EDDD when impairment date is missing). Controls: age at the latest visit = max(last vr_npd age, age at exam 1 + latest
    # dementia-review date).
    npd['b0'] = num(npd.age) - num(npd.examdate) / 365.25; b0 = npd.groupby('shareid').b0.median()
    a3 = num(npd.age).groupby(npd.shareid).max()
    dem['imp'] = num(dem.IMPAIRMENT_DATE).fillna(num(dem.EDDD)); dem['rev'] = num(dem.REVIEW_DATE)
    onset = dem[dem.d.between(1, 4)].groupby('shareid').imp.min(); lastrev = dem.groupby('shareid').rev.max()
    s2 = num(npd.sex).groupby(npd.shareid).first()
    osa = pd.read_csv(PH + 'Only_Sex_And_Age.csv', dtype=str).merge(npd[['dbGaP_Subject_ID', 'shareid']].drop_duplicates(), on='dbGaP_Subject_ID')
    s1 = osa.drop_duplicates('shareid').set_index('shareid').sex.map(num)
    case_age = ad.IID.map(b0) + ad.IID.map(onset) / 365.25
    ctrl_age = pd.concat([ad.IID.map(a3), ad.IID.map(b0) + ad.IID.map(lastrev) / 365.25], axis=1).max(axis=1)
    ad['Age'] = np.where(ad.AD == 1, case_age, ctrl_age)
    # AGE RECOVERY (206_fhs_age_recover.py), only for people whose age above is missing: age at exam 1 from the newer neuropsychology
    # file vr_npn when there is no vr_npd visit; case onset = MILD_DATE (onset of mild dementia) when IMPAIRMENT_DATE and EDDD are both
    # missing; controls also use the latest vr_npn age. Existing ages are not changed.
    PN = G + 'GT_ADMIX/scripts/dbGAP_SRAtoolkit/FRAMINGHAM/PHENO/'
    npn = pd.read_csv(PN + 'phs000007.v34.pht015172.v1.p15.c1.vr_npn_2022_a_1761s.HMB-IRB-MDS.txt', sep='\t', comment='#', dtype=str, low_memory=False)
    npn['b0'] = num(npn.age) - num(npn.examdate) / 365.25; b0n = npn.groupby('shareid').b0.median(); a3n = num(npn.age).groupby(npn.shareid).max()
    mild =num(dem.loc[dem.d.between(1, 4), 'MILD_DATE']).groupby(dem.loc[dem.d.between(1, 4), 'shareid']).min()
    b0x = ad.IID.map(b0).fillna(ad.IID.map(b0n)); onx = ad.IID.map(onset).fillna(ad.IID.map(mild))
    case_x = b0x + onx / 365.25
    ctrl_x = pd.concat([ad.IID.map(a3), ad.IID.map(a3n), b0x + ad.IID.map(lastrev) / 365.25], axis=1).max(axis=1)
    rec = pd.Series(np.where(ad.AD == 1, case_x, ctrl_x), index=ad.index); miss = ad.Age.isna() & rec.notna()
    ad['age_src'] = np.where(ad.Age.notna(), 'original', np.where(miss, 'recovered', 'none'))
    ad.loc[miss, 'Age'] = rec[miss]
    if 'sex' in npn.columns: s2 = s2.combine_first(num(npn.sex).groupby(npn.shareid).first())
    P('FHS age recovery: recovered', int(miss.sum()), 'people', ad[miss].AD.value_counts().to_dict(), '| still missing', int(ad.Age.isna().sum()))
    ad[miss][['IID', 'AD', 'Age']].to_csv(C + 'test/fhs_age_recovered.tsv', sep='\t', index=False)
    ad['Female'] = (ad.IID.map(s2).fillna(ad.IID.map(s1)) == 2).astype(float)
    P('FHS AD ages: cases with onset age', int(((ad.AD == 1) & ad.Age.notna()).sum()), 'of', int((ad.AD == 1).sum()),
      '; controls with age', int(((ad.AD == 0) & ad.Age.notna()).sum()), 'of', int((ad.AD == 0).sum()))
    ad = ad[~ad.IID.isin(nonwhite)]; x = x[~x.IID.isin(nonwhite)]
    ap = apoe_raw('fhs', C + 'geno/fhs/apoe.raw')
    write_test('fhs_NHW_setB', bf, ad.dropna(subset=['Age']), ap)
    B = set(pd.read_csv(C + 'test/fhs_NHW_setB.tsv', sep='\t', dtype=str).IID)
    write_train('fhs_NHW_setA', bf, x[~x.IID.isin(B)], ['MEM', 'EXF', 'LAN'], ['Age', 'Sex'])
# ------------------------------------------------------------------ WHI
if 'whi' in co_list:
    subs = ['share', 'whims', 'garnet', 'lls']
    for s in subs: merge('whi', '_' + s)
    bf = C + 'geno/whi/all'
    if not os.path.exists(bf + '.bed'):
        L = C + 'geno/whi/merge_subs.txt'; open(L, 'w').write(''.join(C + f'geno/whi/all_{s}\n' for s in subs))
        run(f'{P1} --merge-list {L} --make-bed --threads 16 --memory 100000 --out {bf} || true')
        if not os.path.exists(bf + '.bed'):  # strand/multi-allelic conflicts: drop them and merge again
            for s in subs: run(f'{P1} --bfile {C}geno/whi/all_{s} --exclude {bf}-merge.missnp --make-bed --out {C}geno/whi/all_{s}_x')
            open(L, 'w').write(''.join(C + f'geno/whi/all_{s}_x\n' for s in subs)); run(f'{P1} --merge-list {L} --make-bed --threads 16 --memory 100000 --out {bf}')
    M = []
    for f in glob.glob(G + 'WHI/analysis/assoc/*/*_master_pheno.tsv'):
        M.append(pd.read_csv(f, sep='\t', dtype=str))
    M = pd.concat(M); P('WHI master rows', len(M), 'files', len(glob.glob(G + 'WHI/analysis/assoc/*/*_master_pheno.tsv')))
    M['ADn'] = num(M.AD); M = M.sort_values('ADn', ascending=False).drop_duplicates('IID')
    mm = pd.read_csv(G + 'WHI/analysis/assoc/cognition/mmse3_raw.tsv', sep='\t', dtype=str).rename(columns={'SUBJID': 'IID'})
    anc = {'White': 'NHW', 'Black': 'NHB', 'Hispanic': 'Hispanic', 'AsianPI': 'Asian'}
    M['anc'] = M.RACE_LABEL.map(anc)
    aps = [apoe_raw('whi', f) for f in glob.glob(C + 'geno/whi/apoe_*.raw')]; ap = pd.concat([a for a in aps if a is not None]).drop_duplicates('IID')
    gi = set(fam(bf).IID); M = M[M.IID.isin(gi)]
    A = M.merge(mm[['IID', 'MMSE_MEAN']], on='IID'); A['MMSE3'] = num(A.MMSE_MEAN); A = A[A.MMSE3.notna()]
    A['Age'] = num(A.AGE)
    Bt = M[M.ADn.isin([1, 2]) & ~M.IID.isin(A.IID)].copy()
    # WHI has no onset date in the master phenotype: age at the end of follow-up (latest contact) is used for cases and controls
    Bt['AD'] = (Bt.ADn == 2).astype(int); Bt['Age'] = num(Bt.AGE_ENDFU).fillna(num(Bt.AGE)); Bt['Female'] = 1.0
    for g in ['NHW', 'NHB', 'Hispanic', 'Asian']:
        a = A[A.anc == g]; b = Bt[Bt.anc == g]
        P('WHI', g, 'setA (3MSE)', len(a), 'setB', len(b), 'cases', int(b.AD.sum()))
        if len(a) >= 1000: write_train(f'whi_{g}_setA', bf, a, ['MMSE3'], ['Age'])
        if int(b.AD.sum()) >= 50: write_test(f'whi_{g}_setB', bf, b.dropna(subset=['Age']), ap)
# ------------------------------------------------------------------ MESA
if 'mesa' in co_list:
    bf = merge('mesa')
    d = pd.read_csv(G + 'NotBackedUp/New_QC_user/MESA/MESA_PHENO_FINAL_4284_indv.csv', encoding='utf-8-sig', dtype=str)
    d = d.rename(columns={'EPIMEM': 'MEM', 'EXECUTIVE': 'EXF', 'LANGUAGE': 'LAN'}); d['Age'] = num(d.Age); d['Sex'] = num(d.Sex)
    fm = fam(bf); P('MESA geno', len(fm), 'pheno', len(d), 'matched', int(d.IID.isin(fm.IID).sum()), 'example fam IID', fm.IID.head(3).tolist())
    for r, g in [('1', 'NHW'), ('3', 'NHB'), ('4', 'Hispanic'), ('2', 'Asian')]:
        x = d[(d.race == r) & d.IID.isin(fm.IID)]
        P('MESA', g, len(x))
        if len(x) >= 1000: write_train(f'mesa_{g}', bf, x, ['MEM', 'EXF', 'LAN'], ['Age', 'Sex'])
# ------------------------------------------------------------------ GAPP
if 'gapp' in co_list:
    bf = merge('gapp')
    p = pd.read_csv(G + 'shared/collaborator/ptau_plama_work/data/merged_GAPP_ptau217_231_final.txt', sep='\t', dtype=str)
    p = p.loc[:, ~p.columns.duplicated()]
    fm = fam(bf); fm['GT'] = fm.IID.str.replace(r'^GAPP_\d+_', '', regex=True); p = p.merge(fm[['IID', 'GT']].rename(columns={'IID': 'GIID'}), left_on='IID', right_on='GT')
    old = pd.read_csv(G + 'NotBackedUp/New_QC_user/merged_hispanic/percohort/GAPP/pheno.txt', sep='\t', dtype=str)
    P('GAPP STATUS x earlier PHENO', pd.crosstab(p.STATUS, p.GIID.map(old.set_index('IID').PHENO).fillna('NA')).to_dict())
    p = p[p.STATUS.isin(['0', '2'])].copy(); p['AD'] = (p.STATUS == '2').astype(int)
    p['Age'] = num(p.AGE); p['Female'] = (num(p.SEX) == 2).astype(float); p['IID'] = p.GIID
    ap = apoe_raw('gapp', C + 'geno/gapp/apoe.raw')
    if ap is None:  # fall back to the APOE genotype in the phenotype file
        ap = pd.DataFrame({'IID': p.IID, 'APOE4': p.APOE.fillna('').str.count('4').astype(float)})
    write_test('gapp_Hispanic', bf, p, ap)
# ------------------------------------------------------------------ HCHS/SOL
if 'hchs' in co_list:
    bf = merge('hchs')
    d = pd.read_csv(G + 'GT_ADMIX/scripts/dbGAP_SRAtoolkit/HSOL/phs000810.v2.pht004715.v2.p2.c2.HCHS_SOL_Cohort_Subject_Phenotypes.HMB.txt', sep='\t', comment='#', dtype=str, low_memory=False)
    d = d.rename(columns={'SUBJECT_ID': 'IID'}); d['SEVLT3'] = num(d.SEVLT_3TRIALS); d['SEVLTR'] = num(d.SEVLT_RECALL); d['Age'] = num(d.AGE); d['Sex'] = num(d.GENDERNUM)
    d = d[d[['SEVLT3', 'SEVLTR']].notna().any(axis=1)]
    write_train('hchs_Hispanic', bf, d, ['SEVLT3', 'SEVLTR'], ['Age', 'Sex'])
f = C + 'SETS.tsv'
old = pd.read_csv(f, sep='\t') if os.path.exists(f) else pd.DataFrame()
new = pd.DataFrame(ROWS)
if len(old): old = old[~old.set.isin(new.set)]
pd.concat([old, new]).to_csv(f, sep='\t', index=False); P('DONE', co_list)
