#!/usr/bin/env python3
# 296: MESA (White, Black, Hispanic, Chinese) and MHAS test sets for full-ADSP PRS association analyses (no clinical diagnosis, so no AUC;
#). Writes c7/mm/<set>.{tsv,keep,pca.eigenvec}. Within each set: unrelated people (plink2 --king-cutoff 0.0884 on
# LD-pruned common SNPs), 10 within-set PCs. Read-only on sources.
# MESA: MESA_PHENO_FINAL_4284_indv.csv (race 1 White, 2 Chinese, 3 Black, 4 Hispanic; 7 cognitive domain scores; APOE e4/e2 counts; educ1;
#       Age; Sex), genotypes c7/geno/mesa/all (TOPMed, HM3).
# MHAS: multiPHENO_aug2024.txt (2018 wave cognition: immediate/delayed word recall, verbal fluency, visual scan, serial 7s, construction,
#       construction recall, orientation; ADL+IADL functional score; APOE e4 count; education; age; sex) + phenotype_MHAS_PCcleaned_11.08.2021
#       (global NAT/EUR/AFR ancestry, APOE genotype) + mhas_simple_diagnosis (non-clinical dementia flag, association only);
#       genotypes c7/hm3geno/mhas_all (293_mhas_geno.sh). Ages >= 50 kept.
# Usage: 296_mm_tests.py mesa|mhas|u19
import sys, os, glob, subprocess, numpy as np, pandas as pd
G = '/path/to/lab/'; R = G + 'project/'; C = R + 'c7/'; O = C + 'mm/'; os.makedirs(O, exist_ok=True)
P2 = 'plink2'; num = lambda s: pd.to_numeric(s, errors='coerce')
def run(c):
    print('RUN', c[:250], flush=True); r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
def fam(bf): return pd.read_csv(bf + '.fam', sep=r'\s+', header=None, usecols=[0, 1], dtype=str).rename(columns={0: 'FID', 1: 'IID'})
LOG = []
def build(name, bf, d):
    f = fam(bf); d = d.drop_duplicates('IID').merge(f, on='IID'); n0 = len(d)
    d[['FID', 'IID']].to_csv(O + name + '.keep0', sep='\t', index=False, header=False)
    run(f'{P2} --bfile {bf} --keep {O}{name}.keep0 --maf 0.05 --geno 0.05 --indep-pairwise 200 50 0.2 --threads 8 --out {O}tmp_{name}')
    run(f'{P2} --bfile {bf} --keep {O}{name}.keep0 --extract {O}tmp_{name}.prune.in --king-cutoff 0.0884 --threads 8 --out {O}tmp_{name}')
    ki = pd.read_csv(O + f'tmp_{name}.king.cutoff.in.id', sep='\t', dtype=str); ki.columns = [c.lstrip('#') for c in ki.columns]
    d = d[d.IID.isin(set(ki.IID))]; d[['FID', 'IID']].to_csv(O + name + '.keep', sep='\t', index=False, header=False)
    run(f'{P2} --bfile {bf} --keep {O}{name}.keep --extract {O}tmp_{name}.prune.in --pca 10 --threads 8 --out {O}{name}.pca')
    d.to_csv(O + name + '.tsv', sep='\t', index=False, na_rep='NA')
    s = f'{name}: genotyped with phenotype {n0}, unrelated {len(d)}, age mean {d.Age.mean():.1f} (range {d.Age.min():.0f}-{d.Age.max():.0f}), APOE e4 carriers {int((d.APOE4 > 0).sum())}'
    print(s, flush=True); LOG.append(s)
co = sys.argv[1]
if co == 'mesa':
    bf = C + 'mm/geno/mesa/all'   # 306: HM3 IDs in sorted allele order (was c7/geno/mesa/all, ~49% of HM3)
    d = pd.read_csv(G + 'NotBackedUp/New_QC_user/MESA/MESA_PHENO_FINAL_4284_indv.csv', encoding='utf-8-sig', dtype=str)
    d = pd.DataFrame({'IID': d.IID, 'race': d.race, 'Age': num(d.Age), 'Sex': num(d.Sex), 'Educ': num(d.educ1), 'APOE4': num(d['APOE.e4']), 'APOE2': num(d['APOE.e2']),
                      **{t: num(d[t]) for t in ['EPIMEM', 'EXECUTIVE', 'LANGUAGE', 'SEMANTIC', 'WORKING', 'ORIENTATION', 'SPATIAL']}})
    for r, g in [('1', 'NHW'), ('3', 'NHB'), ('4', 'Hispanic'), ('2', 'Asian')]:
        build(f'mesa_{g}', bf, d[(d.race == r) & d.Age.notna() & d.APOE4.notna()].drop(columns='race'))
elif co == 'mhas':
    bf = C + 'mm/geno/mhas/all'   # 306 (was c7/hm3geno/mhas_all from 293, ~48% of HM3)
    m = pd.read_csv(G + 'GT_ADMIX/MHAS_imputation/JAN2022/pheno/multiPHENO_aug2024.txt', sep=None, engine='python', dtype=str)
    T = ['iwr_18', 'dwr_18', 'verbal_fluency_num_18', 'visual_scan_18', 'serial7_18', 'construction_18', 'construction_m_18', 'orientation_18', 'FUNCTIONAL_IMPAIRMENT_ADLplusIADL']
    d = pd.DataFrame({'IID': m.IID, 'GenID': m.GenID, 'Age': num(m.age), 'Sex': num(m.sex), 'Educ': num(m.education), 'APOE4': num(m.APOEe4), **{t: num(m[t]) for t in T}})
    p = pd.read_csv(G + 'MHAS/PHENO/phenotype_MHAS_PCcleaned_11.08.2021.txt', sep=None, engine='python', dtype=str).drop_duplicates('IID')
    d = d.merge(pd.DataFrame({'IID': p.IID, 'NAT': num(p.NAT), 'EUR': num(p.EUR), 'AFR': num(p.AFR), 'APOE2': num(p.APOE2_final)}), on='IID', how='left')
    dm = pd.read_csv(G + 'MHAS/PHENO/mhas_simple_diagnosis_vcfID.txt', sep='\t', dtype=str).drop_duplicates('IID')
    d = d.merge(pd.DataFrame({'IID': dm.IID, 'dementia_nc': num(dm.dementia)}), on='IID', how='left')
    print('dup IIDs in multiPHENO', int(d.IID.duplicated().sum()), 'NAT available', int(d.NAT.notna().sum()), flush=True)
    build('mhas', bf, d[d.Age.notna() & (d.Age >= 50) & d.APOE4.notna() & d.IID.notna()])
elif co == 'u19':
    # U19 (Caribbean/Hispanic): every genotyped person with harmonised U19 memory / executive / language composites
    # (data/u19/u19_cog.tsv; NCI, MCI, AD, other dementia) -> set u19; cognitively unimpaired (NCI) only -> set u19_cu. Clinical diagnosis is
    # not used as an outcome here (AUC is done in the U19 AD case/control test set). HM3 genotypes from geno/u19/chr* (same recipe as
    # prs/hm3geno/u19_setB). APOE e4 = 2 - T dosage at rs429358 (19:44908684:T:C, data/final/u19_apoe.raw). U19 people related (KING >= 0.177)
    # to anyone in the full-ADSP training sets are removed (291_fa_king.py on these genotypes; output kept in c7/mm/, not data/fa/king/).
    c = pd.read_csv(R + 'data/u19/u19_cog.tsv', sep='\t', dtype=str); ps = pd.read_csv(R + 'geno/u19/chr22.psam', sep='\t', dtype=str)
    c = c[c.WGS_ID.isin(set(ps.IID))].drop_duplicates('WGS_ID')
    gd = O + 'geno/'; os.makedirs(gd, exist_ok=True); pd.DataFrame({'FID': c.WGS_ID, 'IID': c.WGS_ID}).to_csv(gd + 'u19.keep', sep='\t', index=False, header=False)
    if not os.path.exists(gd + 'u19_all.bed'):
        for ch in range(1, 23): run(f'{P2} --pfile {R}geno/u19/chr{ch} --keep {gd}u19.keep --extract {R}ref/hm3_common.ids --rm-dup exclude-all --make-bed --threads 8 --out {gd}u19_chr{ch}')
        open(gd + 'u19.list', 'w').write(''.join(f'{gd}u19_chr{ch}\n' for ch in range(2, 23)))
        run(f'plink --bfile {gd}u19_chr1 --merge-list {gd}u19.list --make-bed --allow-no-sex --out {gd}u19_all')
    if not os.path.exists(O + 'king_u19all.tsv'):
        run(f'python3 {R}scripts/291_fa_king.py u19mm {gd}u19_all'); os.replace(R + 'data/fa/king/king_u19mm.tsv', O + 'king_u19all.tsv')
    k = pd.read_csv(O + 'king_u19all.tsv', sep='\t', dtype=str)
    tr = set().union(*[set(pd.read_csv(f, sep='\t', header=None, dtype=str)[1]) for f in glob.glob(R + 'data/fa/fa*.keep')])
    rel = set(k[k.ADSP_IID.isin(tr)].OTHER_IID); print('U19 people related to full-ADSP training people:', len(rel), flush=True)
    ap = pd.read_csv(R + 'data/final/u19_apoe.raw', sep=r'\s+', dtype=str); col = [x for x in ap.columns if x.startswith('19:44908684')][0]
    ap = pd.DataFrame({'IID': ap.IID, 'APOE4': 2 - num(ap[col])})
    d = pd.DataFrame({'IID': c.WGS_ID, 'Age': num(c.Age_exam), 'Sex': num(c.Sex), 'Educ': num(c.Education), 'CDX': c.CDX,
                      'U19_MEM': num(c.U19_MEM), 'U19_EXF': num(c.U19_EXF), 'U19_LAN': num(c.U19_LAN)}).merge(ap, on='IID', how='left')
    d = d[~d.IID.isin(rel) & d.Age.notna() & d.APOE4.notna()]
    print('U19 CDX', d.CDX.value_counts().to_dict(), 'APOE e4 allele freq', round(d.APOE4.mean() / 2, 3), flush=True)
    LOG.append(f'U19 related to full-ADSP training removed: {len(rel)}')
    build('u19', gd + 'u19_all', d); build('u19_cu', gd + 'u19_all', d[d.CDX == 'NCI'])
open(O + f'build_{co}.log', 'w').write('\n'.join(LOG) + '\n')
