#!/usr/bin/env python3
# 291: KING relatedness between all ADSP genotyped people and one external cohort (for removing related people from full-ADSP training,
# 290_fa_sets.py final). SNPs: ADSP LD-pruned set (geno/adsp/all_pruned) present in the cohort, MAF >= 0.05 in the cohort.
# Output data/fa/king/king_<cohort>.tsv (ADSP_IID, OTHER_IID, KINSHIP, NSNP; pairs with KINSHIP >= 0.177 = first degree or closer).
# Usage: 291_fa_king.py COHORT [PLINK_PREFIX]   (fhs whi whicap gapp u19 mesa; mhas with its prefix)
import sys, os, subprocess, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import R, C, TESTS
P2 = 'plink2'; P1 = 'plink'
co = sys.argv[1]; K = R + 'data/fa/king/'; T = K + f'tmp_{co}/'; os.makedirs(T, exist_ok=True)
src = sys.argv[2] if len(sys.argv) > 2 else {'gapp': TESTS['gapp']['bed'], 'u19': TESTS['u19']['bed']}.get(co, C + f'geno/{co}/all')
def run(c):
    print('RUN', c[:200], flush=True); r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
ap = set(pd.read_csv(R + 'geno/adsp/all_pruned.pvar', sep='\t', comment='#', header=None, usecols=[2], dtype=str)[2])
ids = set(pd.read_csv(src + '.bim', sep='\t', header=None, usecols=[1], dtype=str)[1]); common = sorted(ap & ids)
open(T + 'snps', 'w').write('\n'.join(common) + '\n'); print(co, 'common SNPs', len(common), flush=True)
run(f'{P2} --bfile {src} --extract {T}snps --maf 0.05 --make-bed --threads 16 --memory 100000 --out {T}o')
run(f'{P2} --pfile {R}geno/adsp/all_pruned --extract {T}o.bim --make-bed --threads 16 --memory 100000 --out {T}a')
for p, tag in [('o', 'T'), ('a', 'A')]:
    f = pd.read_csv(T + p + '.fam', sep=r'\s+', header=None, usecols=[0, 1], dtype=str)
    pd.DataFrame({0: f[0], 1: f[1], 2: tag, 3: [f'{tag}{i}' for i in range(len(f))]}).to_csv(T + p + '.upd', sep='\t', header=False, index=False)
    pd.DataFrame({'new': [f'{tag}{i}' for i in range(len(f))], 'old': f[1]}).to_csv(T + p + '.map', sep='\t', index=False)
    run(f'{P1} --bfile {T}{p} --update-ids {T}{p}.upd --make-bed --out {T}{p}2')
run(f'{P1} --bfile {T}a2 --bmerge {T}o2 --make-bed --allow-no-sex --out {T}m || true')
if os.path.exists(T + 'm-merge.missnp'):
    for p in ['a2', 'o2']: run(f'{P1} --bfile {T}{p} --exclude {T}m-merge.missnp --make-bed --out {T}{p}x')
    run(f'{P1} --bfile {T}a2x --bmerge {T}o2x --make-bed --allow-no-sex --out {T}m')
run(f'{P2} --bfile {T}m --make-king-table --king-table-filter 0.177 --threads 16 --memory 100000 --out {T}k')
k = pd.read_csv(T + 'k.kin0', sep='\t', dtype=str); k.columns = [c.lstrip('#') for c in k.columns]
k = k[(k.FID1 != k.FID2)]
mo = dict(pd.read_csv(T + 'o.map', sep='\t', dtype=str).values); ma = dict(pd.read_csv(T + 'a.map', sep='\t', dtype=str).values)
out = pd.DataFrame({'ADSP_IID': [ma[a] if f == 'A' else ma[b] for a, b, f in zip(k.IID1, k.IID2, k.FID1)],
                    'OTHER_IID': [mo[b] if f == 'A' else mo[a] for a, b, f in zip(k.IID1, k.IID2, k.FID1)], 'KINSHIP': k.KINSHIP, 'NSNP': k.NSNP})
out.to_csv(K + f'king_{co}.tsv', sep='\t', index=False)
print('DONE', co, 'pairs >= 0.177', len(out), 'dup >= 0.354', int((out.KINSHIP.astype(float) >= 0.354).sum()), 'ADSP people', out.ADSP_IID.nunique(), 'cohort people', out.OTHER_IID.nunique())
