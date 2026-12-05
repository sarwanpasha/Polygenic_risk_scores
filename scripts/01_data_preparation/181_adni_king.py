#!/usr/bin/env python3
# ADNI duplicates (KING kinship >= 0.354: duplicate sample / monozygotic twin) against one whole cohort used in the 7-cohort chapter.
# ADNI side: every genotyped person of the ADNI diagnosis file. Other side: the whole cohort (covers its training and test sets).
# SNPs: ADNI LD-pruned common SNPs (180_adni_prep.py) present in the other cohort. Read-only on sources; writes c7/adni/king/.
# Usage: 181_adni_king.py COHORT   (adsp fhs mesa whi hchs u19 gapp)
import sys, os, subprocess, pandas as pd, numpy as np
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import R, C, TESTS
P2 = 'plink2'; P1 = 'plink'
DX = '/path/to/lab/ADNI/pheno/DIAGNOSIS ADNI GT.xlsx'
co = sys.argv[1]; G = C + 'geno/adni/'; K = C + 'adni/king/'; T = K + f'tmp_{co}/'
os.makedirs(T, exist_ok=True)
LOG = open(K + f'king_{co}.log', 'w')
def P(*a):
    s = ' '.join(map(str, a)); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def run(c):
    P('RUN', c[:250]); r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
fam = pd.read_csv(G + 'all.fam', sep=r'\s+', header=None, usecols=[0, 1], names=['FID', 'IID'], dtype=str)
dx = pd.read_excel(DX, dtype=str, usecols=['PTID'])
a = fam[fam.IID.isin(set(dx.PTID))]; a.to_csv(T + 'adni.keep', sep='\t', header=False, index=False)
P('ADNI genotyped people in the diagnosis file', len(a))
pin = set(open(G + 'tmp/prune.prune.in').read().split())
if co == 'adsp':
    src = f'--pfile {R}geno/adsp/all_pruned'
    ids = pd.read_csv(R + 'geno/adsp/all_pruned.pvar', sep='\t', comment='#', header=None, usecols=[2], dtype=str)[2]
elif co in ('u19', 'gapp'):
    b = TESTS['u19' if co == 'u19' else 'gapp']['bed']; src = f'--bfile {b}'
    ids = pd.read_csv(b + '.bim', sep='\t', header=None, usecols=[1], dtype=str)[1]
else:
    src = f'--bfile {C}geno/{co}/all'
    ids = pd.read_csv(C + f'geno/{co}/all.bim', sep='\t', header=None, usecols=[1], dtype=str)[1]
common = sorted(pin & set(ids)); open(T + 'snps', 'w').write('\n'.join(common) + '\n')
P(co, 'common pruned SNPs', len(common))
run(f'{P2} {src} --extract {T}snps --make-bed --threads 16 --memory 100000 --out {T}o')
run(f'{P2} --bfile {G}all --keep {T}adni.keep --extract {T}snps --make-bed --threads 16 --memory 100000 --out {T}a')
of = pd.read_csv(T + 'o.fam', sep=r'\s+', header=None, usecols=[0, 1], dtype=str)
up = pd.DataFrame({0: of[0], 1: of[1], 'nf': 'T', 'ni': ['T' + str(i) for i in range(len(of))]})
up.to_csv(T + 'o.upd', sep='\t', header=False, index=False)
idmap = dict(zip(up.ni, of[1]))
run(f'{P1} --bfile {T}o --update-ids {T}o.upd --make-bed --out {T}o2')
subprocess.run(f'{P1} --bfile {T}a --bmerge {T}o2 --make-bed --threads 16 --memory 100000 --out {T}m', shell=True, capture_output=True, text=True)
if not os.path.exists(T + 'm.bed'):
    run(f'{P1} --bfile {T}a --exclude {T}m-merge.missnp --make-bed --out {T}a2')
    run(f'{P1} --bfile {T}o2 --exclude {T}m-merge.missnp --make-bed --out {T}o3')
    run(f'{P1} --bfile {T}a2 --bmerge {T}o3 --make-bed --threads 16 --memory 100000 --out {T}m')
nsnp = sum(1 for _ in open(T + 'm.bim')); P('merged SNPs', nsnp, 'other N', len(of))
run(f'{P2} --bfile {T}m --make-king-table --king-table-filter 0.354 --threads 16 --memory 100000 --out {T}k')
k = pd.read_csv(T + 'k.kin0', sep='\t', dtype=str); k.columns = [c.lstrip('#') for c in k.columns]
cross = k[(k.FID1 == 'T') != (k.FID2 == 'T')].copy()
cross['ADNI_IID'] = np.where(cross.FID1 == 'T', cross.IID2, cross.IID1)
cross['OTHER_IID'] = [idmap[x] for x in np.where(cross.FID1 == 'T', cross.IID1, cross.IID2)]
cross['cohort'] = co
cross[['ADNI_IID', 'OTHER_IID', 'cohort', 'KINSHIP', 'NSNP']].to_csv(K + f'king_{co}.tsv', sep='\t', index=False)
P(co, 'duplicate pairs', len(cross), 'ADNI people', cross.ADNI_IID.nunique(), 'kinship min',
  cross.KINSHIP.astype(float).min() if len(cross) else 'NA', 'SNPs', nsnp)
for f in os.listdir(T): os.remove(T + f)
os.rmdir(T); P('DONE')
