#!/usr/bin/env python3
# 250b: WHICAP Hispanic test set (same rules as 153_c7_pheno.py write_test). Person-level AD case/control from 246c (c7/whicap/whicap_person_pheno.tsv):
# case = AD at any visit (age at first AD visit >= 60), control = never demented (latest visit age >= 65), ages > 90 coded 91; self-reported Hispanic.
# Overlap with our training GWAS: (1) WHICAP IDs mapped to ADSP SUBJIDs (a collaborator's whicap_mapping) that are in any chapter-13 training set (data/anc/*_disj.keep,
# c7 train keeps) are removed; (2) KING duplicates (kinship >= 0.354) with the ADSP Hispanic training sets (WGS, same HM3 IDs) are removed.
# Outputs c7/test/whicap_Hispanic.{tsv,apoe,keep,pca.*}, c7/hm3geno/whicap_Hispanic.*, c7/whicap/build_log.txt. Read only on sources.
import os, glob, subprocess, numpy as np, pandas as pd
G = '/path/to/lab/'; R = G + 'project/'; C = R + 'c7/'; W = C + 'whicap/'; GW = C + 'geno/whicap/'; TMP = W + 'tmp/'; os.makedirs(TMP, exist_ok=True)
P2 = 'plink2'; P1 = 'plink'
LOG = open(W + 'build_log.txt', 'w')
def P(*a):
    s = ' '.join(map(str, a)); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True, executable='/bin/bash')
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
    return r.stdout
# ---- merge chromosomes
bf = GW + 'all'
if not os.path.exists(bf + '.bed'):
    open(GW + 'merge.txt', 'w').write(''.join(GW + f'chr{c}\n' for c in range(1, 23)))
    run(f'{P1} --merge-list {GW}merge.txt --make-bed --threads 16 --memory 100000 --out {bf}')
fam = pd.read_csv(bf + '.fam', sep=r'\s+', header=None, dtype=str, usecols=[0, 1], names=['FID', 'IID'])
P('genotyped WHICAP people', len(fam), 'variants', sum(1 for _ in open(bf + '.bim')))
# ---- phenotype
p = pd.read_csv(W + 'whicap_person_pheno.tsv', sep='\t', dtype={'IID': str})
d = p[(p.ethn == 3) & p.AD.isin([0, 1]) & p.IID.isin(fam.IID)].copy()
P('Hispanic, AD status, genotyped', len(d), 'cases', int((d.AD == 1).sum()))
d['Age'] = np.where(d.Age > 90, 91, d.Age); n0 = len(d)
d = d[((d.AD == 1) & (d.Age >= 60)) | ((d.AD == 0) & (d.Age >= 65))].copy(); d['Female'] = d.sex
P('age rule kept', len(d), 'of', n0, 'cases', int((d.AD == 1).sum()), 'controls', int((d.AD == 0).sum()))
# ---- (1) ID overlap with ADSP training sets
mp = pd.read_csv(G + 'shared/collaborator/WHICAP_multipheno_analysis/multipheno_processed_1/whicap_mapping', sep='\t', dtype=str)
w2s = dict(zip(mp.subject_key_original, mp.SUBJID))
sub = lambda s: s.str.split('-').str[:3].str.join('-')
TR = sorted(glob.glob(R + 'data/anc/*_disj.keep')) + sorted(glob.glob(C + 'train/*.keep'))  # training sets used in chapter 13 (the *_full sets are not)
inTR = {}
for f in TR:
    k = pd.read_csv(f, sep=r'\s+', header=None, dtype=str); s = set(sub(k[k.columns[-1]]))
    hit = d.IID.map(w2s).isin(s); n = int(hit.sum())
    if n: inTR[os.path.basename(f)] = n
    d.loc[hit, 'in_' + os.path.basename(f)] = 1
P('WHICAP test people mapped to an ADSP training set:', inTR)
idcols = [c for c in d.columns if c.startswith('in_')]
d['idoverlap'] = d[idcols].notna().any(axis=1) if idcols else False
P('removed by ID mapping', int(d.idoverlap.sum()), '(cases', int(d[d.idoverlap].AD.sum()), ')')
d = d[~d.idoverlap].copy()
# ---- (2) KING duplicates with the ADSP Hispanic training sets (WGS; HM3 IDs identical)
ktr = pd.concat([pd.read_csv(R + f'data/anc/{s}.keep', sep=r'\s+', header=None, dtype=str) for s in ['adspHispanic_ad_disj', 'adspHispanic_cog_disj']]).drop_duplicates()
ktr.to_csv(TMP + 'adsp_hisp_train.keep', sep='\t', header=False, index=False)
d[['IID']].assign(FID=d.IID)[['FID', 'IID']].to_csv(TMP + 'whicap_test.keep', sep='\t', header=False, index=False)
run(f'{P2} --bfile {bf} --keep {TMP}whicap_test.keep --maf 0.05 --geno 0.02 --indep-pairwise 200 50 0.1 --threads 16 --memory 100000 --out {TMP}kp')
run(f'{P2} --bfile {bf} --keep {TMP}whicap_test.keep --extract {TMP}kp.prune.in --make-bed --threads 16 --memory 100000 --out {TMP}wk')
L = []
for c in range(1, 23):
    run(f'{P2} --pfile {R}geno/adsp/chr{c} --keep {TMP}adsp_hisp_train.keep --extract {TMP}kp.prune.in --make-bed --threads 16 --memory 100000 --out {TMP}ak{c}'); L.append(f'{TMP}ak{c}')
open(TMP + 'ak.txt', 'w').write('\n'.join(L) + '\n')
run(f'{P1} --merge-list {TMP}ak.txt --make-bed --threads 16 --memory 100000 --out {TMP}ak')
run(f'{P1} --bfile {TMP}wk --bmerge {TMP}ak --make-bed --threads 16 --memory 100000 --out {TMP}mk || true')
if os.path.exists(TMP + 'mk-merge.missnp'):
    run(f'{P1} --bfile {TMP}wk --exclude {TMP}mk-merge.missnp --make-bed --out {TMP}wk2 && {P1} --bfile {TMP}ak --exclude {TMP}mk-merge.missnp --make-bed --out {TMP}ak2 && {P1} --bfile {TMP}wk2 --bmerge {TMP}ak2 --make-bed --threads 16 --memory 100000 --out {TMP}mk')
P('KING variants', sum(1 for _ in open(TMP + 'mk.bim')))
run(f'{P2} --bfile {TMP}mk --make-king-table --king-table-filter 0.0884 --threads 16 --memory 100000 --out {TMP}king')
k = pd.read_csv(TMP + 'king.kin0', sep='\t', dtype=str); k['K'] = k.KINSHIP.astype(float)
wid = set(d.IID); a = k['IID1'].isin(wid) ^ k['IID2'].isin(wid); x = k[a].copy()
x['W'] = np.where(x.IID1.isin(wid), x.IID1, x.IID2); x['A'] = np.where(x.IID1.isin(wid), x.IID2, x.IID1)
x['mapped_same'] = x.W.map(w2s) == sub(x.A)
x.to_csv(W + 'king_vs_adsp_hisp_train.tsv', sep='\t', index=False)
dup = set(x[x.K >= 0.354].W); rel1 = set(x[(x.K >= 0.177) & (x.K < 0.354)].W)
P('KING pairs WHICAP test x ADSP Hispanic training: duplicates', len(dup), 'of which ID-mapped to the same SUBJID', int(x[(x.K >= 0.354)].mapped_same.sum()), '; first-degree', len(rel1), '; 2nd-degree', int(((x.K >= 0.0884) & (x.K < 0.177)).sum()))
d = d[~d.IID.isin(dup)].copy()
P('final WHICAP Hispanic test set', len(d), 'cases', int((d.AD == 1).sum()), 'controls', int((d.AD == 0).sum()), 'age mean', round(d.Age.mean(), 2), 'female %', round(100 * d.Female.mean(), 1))
# ---- write test files (as 153 write_test)
d = d.merge(fam, on='IID'); n = 'whicap_Hispanic'; kf = C + f'test/{n}.keep'
d[['FID', 'IID']].to_csv(kf, sep='\t', header=False, index=False)
run(f'{P2} --bfile {bf} --keep {kf} --maf 0.05 --geno 0.05 --indep-pairwise 200 50 0.2 --threads 16 --memory 100000 --out {C}test/{n}.prune')
run(f'{P2} --bfile {bf} --keep {kf} --extract {C}test/{n}.prune.prune.in --pca 10 --threads 16 --memory 100000 --out {C}test/{n}.pca')
d[['IID', 'AD', 'Age', 'Female']].to_csv(C + f'test/{n}.tsv', sep='\t', index=False)
ap = pd.read_csv(GW + 'apoe.raw', sep=r'\s+', dtype={'IID': str}); col = [c for c in ap.columns if '44908684' in c][0]
ap = pd.DataFrame({'IID': ap.IID, 'APOE4': ap[col] if col.endswith('_C') else 2 - ap[col]})
ap[ap.IID.isin(d.IID)].to_csv(C + f'test/{n}.apoe', sep='\t', index=False)
P('APOE column', col, 'e4 carrier % cases', round(100 * (d.merge(ap).query('AD == 1').APOE4 >= 1).mean(), 1), 'controls', round(100 * (d.merge(ap).query('AD == 0').APOE4 >= 1).mean(), 1))
run(f'{P2} --bfile {bf} --keep {kf} --make-bed --threads 16 --memory 100000 --out {C}hm3geno/{n}')
P('DONE')
