#!/usr/bin/env python3
# ADNI in the 7-cohort chapter (after 181_adni_king.py). Read-only on sources; writes under c7/ only.
# Phenotype: DIAGNOSIS ADNI GT.xlsx (one row per visit; latest row per person): final_diagnosis (1 = AD, 0 = control; other = not used),
#   age_conversion (age at conversion for cases, age at the latest visit for controls), PHC_Sex (1 male, 2 female), PHC_Education,
#   PHC_Race / PHC_Ethnicity (codes confirmed against ADNIMERGE). Groups: Hispanic = ethnicity 1; NHW / NHB / Asian = race 5 / 3 / 2 with
#   ethnicity 2; anything else (incl. blank ethnicity) = Other (not used).
#   AD sample: cases age_conversion >= 60, controls >= 65; ages > 90 coded 91.
#   Cognition (training, NHW only): ADSP PHC composites PHC_MEM / EXF / LAN at the latest visit with any score (cognition file); age at
#   that visit from the diagnosis file (nearest visit's PHC_Age_Diagnosis + date difference); >= 60; > 90 coded 91.
# Test sets: adni_{NHW,NHB,Hispanic,Asian} (AD sample), with APOE e4 (rs429358 C count, imputed), within-test PCs, HM3 PLINK file.
#   For each training set of the same ancestry from another cohort: ADNI test people that duplicate (KING >= 0.354) someone in that
#   training set -> c7/adni/xdup/<training keep>__<test>.ids (removed by 168 for that setting only).
# Training (NHW only): one ADNI NHW training set per non-ADNI NHW test set = ADNI NHW minus its duplicates with that test set; identical
#   sets shared. Two GWAS per set: cognition (MEM EXF LAN; Age, Sex, 10 PCs) and AD (case/control coded 2/1; Age, Sex, 10 PCs).
#   PLINK c7/geno/adni/adni_<sub>{cog,ad}; c7/train/adni_<sub>{cog,ad}.{keep,pheno,covar}; map c7/adni/subsets2.tsv.
# ADNI people duplicating another ADNI person (KING >= 0.354) keep only the first ID.
import sys, os, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import TESTS, SST, exists_test, exists_sst, R, C
P2 = 'plink2'
SRC = '/path/to/lab/ADNI/final/ADNI_all_TOPMed_R2gt0.8_common'; PH = '/path/to/lab/ADNI/pheno/'
G = C + 'geno/adni/'; T = G + 'tmp/'; D = C + 'adni/'; K = D + 'king/'; XD = D + 'xdup/'
for d in [T, XD, C + 'test', C + 'hm3geno', C + 'train']: os.makedirs(d, exist_ok=True)
LOG = open(D + 'adni_build_log.txt', 'w')
def P(*a):
    s = ' '.join(map(str, a)); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def run(c):
    P('RUN', c[:250]); r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
    return r.stdout
num = lambda s: pd.to_numeric(s.astype(str).str.strip(), errors='coerce')
fam = pd.read_csv(G + 'all.fam', sep=r'\s+', header=None, usecols=[0, 1], names=['FID', 'IID'], dtype=str)
# ---------------------------------------------------------------- ADNI internal duplicates
if not os.path.exists(T + 'self.kin0'):
    run(f'{P2} --bfile {G}all --extract {T}prune.prune.in --make-king-table --king-table-filter 0.354 --threads 16 --memory 100000 --out {T}self')
sk = pd.read_csv(T + 'self.kin0', sep='\t', dtype=str); sk.columns = [c.lstrip('#') for c in sk.columns]
selfdrop = set(sk.IID2); P('ADNI internal duplicate pairs', len(sk), sk[['IID1', 'IID2', 'KINSHIP']].values.tolist()[:20])
# ---------------------------------------------------------------- phenotype
dx = pd.read_excel(PH + 'DIAGNOSIS ADNI GT.xlsx', dtype=str)
for c in ['PHC_Age_Diagnosis', 'age_conversion', 'final_diagnosis', 'PHC_Sex', 'PHC_Education', 'PHC_Race', 'PHC_Ethnicity']: dx[c] = num(dx[c])
dx['date'] = pd.to_datetime(dx.EXAMDATE, errors='coerce')
dx = dx.sort_values(['PTID', 'date', 'PHC_Age_Diagnosis'])
p = dx.groupby('PTID').tail(1).copy()
P('diagnosis file rows', len(dx), 'people', len(p))
for c in ['final_diagnosis', 'age_conversion', 'PHC_Sex', 'PHC_Race', 'PHC_Ethnicity']:
    P('  people with >1 value of', c, int((dx.groupby('PTID')[c].nunique() > 1).sum()))
p['anc'] = np.select([p.PHC_Ethnicity == 1, (p.PHC_Race == 5) & (p.PHC_Ethnicity == 2), (p.PHC_Race == 3) & (p.PHC_Ethnicity == 2),
                      (p.PHC_Race == 2) & (p.PHC_Ethnicity == 2)], ['Hispanic', 'NHW', 'NHB', 'Asian'], 'Other')
p = p.rename(columns={'PTID': 'IID'})
P('genotyped', int(p.IID.isin(fam.IID).sum()), '| removed as internal duplicate', int(p.IID.isin(selfdrop).sum()))
p = p[p.IID.isin(fam.IID) & ~p.IID.isin(selfdrop)].copy()
P('ancestry x final_diagnosis (genotyped)\n' + pd.crosstab(p.anc, p.final_diagnosis.fillna(-9)).to_string())
p['Female'] = np.where(p.PHC_Sex == 2, 1.0, np.where(p.PHC_Sex == 1, 0.0, np.nan)); p['Education'] = p.PHC_Education
ad = p[((p.final_diagnosis == 1) & (p.age_conversion >= 60)) | ((p.final_diagnosis == 0) & (p.age_conversion >= 65))].copy()
ad['AD'] = ad.final_diagnosis.astype(int); ad['Age'] = np.where(ad.age_conversion > 90, 91, ad.age_conversion)
P('AD sample after age rule (cases >= 60, controls >= 65)\n' + pd.crosstab(ad.anc, ad.AD).to_string())
P('  removed by the age rule:', int(p.final_diagnosis.isin([0, 1]).sum() - len(ad)))
# APOE e4 (rs429358 C) from the full imputed data
if not os.path.exists(T + 'apoe.raw'):
    run(f'{P2} --bfile {SRC} --snps 19:44908684:T:C,19:44908822:C:T --export A --threads 4 --out {T}apoe')
ap = pd.read_csv(T + 'apoe.raw', sep=r'\s+', dtype={'IID': str}); c4 = [c for c in ap.columns if c.startswith('19:44908684')][0]
P('APOE column', c4)
ap['APOE4'] = ap[c4] if c4.endswith('_C') else 2 - ap[c4]
mp = pd.read_csv(PH + 'ADNI_TOPMed_merged_pheno.csv', dtype=str, usecols=['ADNIMERGE_bl_PTID', 'ADNIMERGE_bl_APOE4']).dropna().drop_duplicates('ADNIMERGE_bl_PTID')
chk = ap.merge(mp, left_on='IID', right_on='ADNIMERGE_bl_PTID'); chk['r'] = num(chk.ADNIMERGE_bl_APOE4)
P('APOE4 imputed vs ADNIMERGE APOE4: N', len(chk), 'agreement', round(float((chk.APOE4 == chk.r).mean()), 4), '\n' + pd.crosstab(chk.APOE4, chk.r).to_string())
ad = ad.merge(ap[['IID', 'APOE4']], on='IID', how='left')
# cognition (latest visit with any score) with age from the diagnosis file
cg = pd.read_csv(PH + 'ADSP_PHC_COGN_27Oct2026.csv', dtype=str)
for c in ['PHC_MEM', 'PHC_EXF', 'PHC_LAN']: cg[c] = num(cg[c])
cg['date'] = pd.to_datetime(cg.EXAMDATE, errors='coerce')
cg = cg[cg[['PHC_MEM', 'PHC_EXF', 'PHC_LAN']].notna().any(axis=1) & cg.date.notna()].sort_values(['PTID', 'date']).groupby('PTID').tail(1)
cg = cg.rename(columns={'PTID': 'IID', 'PHC_MEM': 'MEM', 'PHC_EXF': 'EXF', 'PHC_LAN': 'LAN'})
dv = dx[dx.date.notna() & dx.PHC_Age_Diagnosis.notna()][['PTID', 'date', 'PHC_Age_Diagnosis']].rename(columns={'PTID': 'IID', 'date': 'ddate'})
m = cg[['IID', 'date']].merge(dv, on='IID'); m['gap'] = (m.date - m.ddate).dt.days
m = m.loc[m.gap.abs().groupby(m.IID).idxmin()]; m['Age'] = m.PHC_Age_Diagnosis + m.gap / 365.25
P('cognition people', len(cg), '| matched to a diagnosis visit', len(m), '| |gap| days median', float(m.gap.abs().median()), 'max', float(m.gap.abs().max()))
cg = cg.merge(m[['IID', 'Age']], on='IID').merge(p[['IID', 'anc', 'Female']], on='IID')
n0 = len(cg); cg = cg[cg.Age >= 60].copy(); cg['Age'] = np.where(cg.Age > 90, 91, cg.Age)
P('cognition genotyped, age >= 60:', len(cg), 'of', n0, '| by ancestry', cg.anc.value_counts().to_dict())
cgN = cg[cg.anc == 'NHW'].copy(); adN = ad[ad.anc == 'NHW'].copy()
def pca(bf, keep, out):
    # LD pruning needs >= 50 people; smaller sets (ADNI Asian) use --bad-ld
    bad = ' --bad-ld' if sum(1 for _ in open(keep)) < 50 else ''
    run(f'{P2} --bfile {bf} --keep {keep} --maf 0.05 --geno 0.05 --indep-pairwise 200 50 0.2{bad} --threads 16 --memory 100000 --out {out}.prune')
    rf = ''
    if bad:  # PCA in < 50 people needs allele frequencies from a larger sample: all genotyped ADNI people
        if not os.path.exists(T + 'allfreq.afreq'): run(f'{P2} --bfile {bf} --freq --threads 16 --memory 100000 --out {T}allfreq')
        rf = f' --read-freq {T}allfreq.afreq'
    run(f'{P2} --bfile {bf} --keep {keep} --extract {out}.prune.prune.in{rf} --pca 10 --threads 16 --memory 100000 --out {out}.pca')
    pc = pd.read_csv(out + '.pca.eigenvec', sep=r'\s+', dtype=str).rename(columns={'#FID': 'FID', '#IID': 'IID'}); return pc
st = []
def stats(name, d, kind):
    r = dict(set=name, kind=kind, N=len(d))
    if 'AD' in d:
        for g, x in [('case', d[d.AD == 1]), ('ctrl', d[d.AD == 0])]:
            r.update({f'n_{g}': len(x), f'age_{g}_mean': round(x.Age.mean(), 2), f'age_{g}_sd': round(x.Age.std(), 2), f'female_{g}_pct': round(100 * x.Female.mean(), 1),
                      f'educ_{g}_mean': round(x.Education.mean(), 2), f'apoe4carrier_{g}_pct': round(100 * (x.APOE4 > 0).mean(), 1)})
    else:
        r.update(age_mean=round(d.Age.mean(), 2), age_sd=round(d.Age.std(), 2), female_pct=round(100 * d.Female.mean(), 1), MEM=int(d.MEM.notna().sum()),
                 EXF=int(d.EXF.notna().sum()), LAN=int(d.LAN.notna().sum()))
    st.append(r); P('STATS', r)
# ---------------------------------------------------------------- test sets
KF = {'ADSP': 'adsp', 'FHS': 'fhs', 'MESA': 'mesa', 'WHI': 'whi', 'HCHS/SOL': 'hchs'}
king = {co: pd.read_csv(K + f'king_{co}.tsv', sep='\t', dtype=str) for co in KF.values()}
for co, k in king.items(): P('KING', co, 'pairs', len(k), 'ADNI people', k.ADNI_IID.nunique())
for g in ['NHW', 'NHB', 'Hispanic', 'Asian']:
    d = ad[ad.anc == g].dropna(subset=['APOE4']).merge(fam, on='IID'); n = f'adni_{g}'
    d[['FID', 'IID']].to_csv(C + f'test/{n}.keep', sep='\t', header=False, index=False)
    d[['IID', 'AD', 'Age', 'Female', 'Education']].to_csv(C + f'test/{n}.tsv', sep='\t', index=False, na_rep='NA')
    d[['IID', 'APOE4']].to_csv(C + f'test/{n}.apoe', sep='\t', index=False)
    run(f'{P2} --bfile {G}all --keep {C}test/{n}.keep --make-bed --threads 16 --memory 100000 --out {C}hm3geno/{n}')
    pca(G + 'all', C + f'test/{n}.keep', C + f'test/{n}')
    stats(n, d, 'test')
    for sn, s in SST.items():
        if s['anc'] != g or not s['keep'] or s['cohort'] not in KF or not exists_sst(sn) or not os.path.exists(s['keep']): continue
        kk = pd.read_csv(s['keep'], sep=r'\s+', header=None, dtype=str); ids = set(kk[kk.columns[-1]]) | set(kk[0])
        kg = king[KF[s['cohort']]]; x = sorted(set(kg.ADNI_IID[kg.OTHER_IID.isin(ids)]) & set(d.IID))
        f = XD + f'{os.path.basename(s["keep"])}__adni{g}.ids'; open(f, 'w').write(''.join(i + '\n' for i in x))
        P(f'  test adni{g} x training {sn} ({os.path.basename(s["keep"])}; {len(ids)} IDs): duplicates removed {len(x)}')
# ---------------------------------------------------------------- NHW training sets (one per non-ADNI NHW test set)
CO_T = {}
for t, td in TESTS.items():
    if td['anc'] != 'NHW' or td['cohort'] in ('ADNI',) or not exists_test(t): continue
    tf = set(pd.read_csv(td['bed'] + '.fam', sep=r'\s+', header=None, usecols=[1], dtype=str)[1])
    kg = king[KF[td['cohort']]]
    # check the test IDs are in the namespace of the KING file's whole-cohort genotypes
    if td['cohort'] == 'ADSP': allids = set(pd.read_csv(R + 'geno/adsp/all_pruned.psam', sep='\t', dtype=str).iloc[:, 1 if 'FID' in open(R + 'geno/adsp/all_pruned.psam').readline() else 0])
    else: allids = set(pd.read_csv(C + f'geno/{KF[td["cohort"]]}/all.fam', sep=r'\s+', header=None, usecols=[1], dtype=str)[1])
    P(f'test {t}: N {len(tf)}; IDs found in whole-cohort genotypes {len(tf & allids)}')
    CO_T[t] = set(kg.ADNI_IID[kg.OTHER_IID.isin(tf)])
    P(f'  ADNI NHW training people duplicating {t}: cognition {len(CO_T[t] & set(cgN.IID))}, AD {len(CO_T[t] & set(adN.IID))}')
subs = {}
for t, x in CO_T.items():
    key = tuple(sorted(x & (set(cgN.IID) | set(adN.IID)))); subs.setdefault(key, []).append(t)
rows = []
for key, tests in subs.items():
    sub = 'NHW' if not key else 'NHWx' + tests[0]
    for kind, d0 in [('cog', cgN), ('ad', adN)]:
        d = d0[~d0.IID.isin(set(key))].copy(); name = f'adni_{sub}{kind}'
        d = d.drop(columns=['FID'], errors='ignore').merge(fam, on='IID')
        kf = C + f'train/{name}.keep'; d[['FID', 'IID']].to_csv(kf, sep='\t', header=False, index=False)
        run(f'{P2} --bfile {G}all --keep {kf} --make-bed --threads 16 --memory 100000 --out {G}{name}')
        pc = pca(G + 'all', kf, C + f'train/{name}')
        cv = d[['FID', 'IID', 'Age', 'Female']].merge(pc[['IID'] + [f'PC{i}' for i in range(1, 11)]], on='IID')
        cv.to_csv(C + f'train/{name}.covar', sep='\t', index=False, na_rep='NA')
        if kind == 'cog': d[['FID', 'IID', 'MEM', 'EXF', 'LAN']].to_csv(C + f'train/{name}.pheno', sep='\t', index=False, na_rep='NA')
        else:
            d['ADc'] = d.AD + 1; d[['FID', 'IID', 'ADc']].rename(columns={'ADc': 'AD'}).to_csv(C + f'train/{name}.pheno', sep='\t', index=False, na_rep='NA')
        stats(name, d, 'train')
    r = dict(sub=sub, tests=','.join(tests), removed=len(key), N_cog=st[-2]['N'], N_ad=st[-1]['N'], n_case=st[-1]['n_case'], n_ctrl=st[-1]['n_ctrl'])
    rows.append(r); P(r)
pd.DataFrame(rows).to_csv(D + 'subsets2.tsv', sep='\t', index=False)
pd.DataFrame(st).to_csv(D + 'adni_stats.tsv', sep='\t', index=False)
P('DONE')
