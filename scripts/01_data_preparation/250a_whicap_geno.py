#!/usr/bin/env python3
# 250a: WHICAP genotypes on the HM3-common variants (same as 151_c7_geno.py gapp/fhs branch). Source (read only): a collaborator's copy of the
# MEGA_MERGE TOPMed-imputed array data (R2 >= 0.80, hg38, IDs chr:pos), shared/collaborator/WHICAP_multipheno_analysis/
# plink_vcf_R2-80_modified_regions_mega_merge/chr<c>_output_modified. Only WHICAP people (IDs W + digits). Matched to HM3 by hg38
# position + alleles (no strand flips: imputed + strand). Output c7/geno/whicap/chr<c>.bed (+ apoe.raw from chr19). Usage: 250a CHR
import sys, os, subprocess, pandas as pd
G = '/path/to/lab/'; R = G + 'project/'; C = R + 'c7/'
P2 = 'plink2'; P1 = 'plink'
c = int(sys.argv[1]); O = C + 'geno/whicap/'; T = O + 'tmp/'; os.makedirs(T, exist_ok=True)
src = G + f'shared/collaborator/WHICAP_multipheno_analysis/plink_vcf_R2-80_modified_regions_mega_merge/chr{c}_output_modified'
def run(cmd):
    print('RUN', cmd[:300], flush=True); r = subprocess.run(cmd, shell=True, capture_output=True, text=True, executable='/bin/bash')
    if r.returncode: raise RuntimeError(cmd + '\n' + r.stdout[-3000:] + r.stderr[-3000:])
    return r.stdout
fam = pd.read_csv(src + '.fam', sep=r'\s+', header=None, dtype=str)
w = fam[fam[1].str.fullmatch(r'W\d+')]; w[[0, 1]].to_csv(T + f'keepW_chr{c}.txt', sep='\t', header=False, index=False)
print('fam', len(fam), 'WHICAP', len(w), flush=True)
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str}); hm = hm[hm.chr == c]
b = pd.read_csv(src + '.bim', sep=r'\s+', header=None, names=['chr', 'snp', 'cm', 'pos', 'a1', 'a2'], dtype={'snp': str, 'chr': str})
if c == 19:
    a = b[b.pos.isin([44908684, 44908822])]
    print('APOE variants', a.to_dict('records'), flush=True)
    a.snp.to_csv(T + 'apoe_snps.txt', header=False, index=False)
    run(f'{P1} --bfile {src} --keep {T}keepW_chr{c}.txt --extract {T}apoe_snps.txt --recode A --out {O}apoe')
    a[['snp', 'a1', 'a2', 'pos']].to_csv(O + 'apoe_snps_info.tsv', sep='\t', index=False)
h = hm[['ID', 'pos38', 'a0', 'a1']].rename(columns={'pos38': 'pos', 'a0': 'h0', 'a1': 'h1'})
m = b.merge(h, on='pos')
same = ((m.a1 == m.h0) & (m.a2 == m.h1)) | ((m.a1 == m.h1) & (m.a2 == m.h0))
amb = (m.h0 + m.h1).isin(['AT', 'TA', 'CG', 'GC'])
m = m[same & ~amb].drop_duplicates('snp', keep=False).drop_duplicates('ID', keep=False)
m[['snp', 'ID']].to_csv(T + f'rename_chr{c}.txt', sep='\t', header=False, index=False)
print('bim', len(b), 'hm3 chr', len(hm), 'matched', len(m), flush=True)
run(f'{P1} --bfile {src} --keep {T}keepW_chr{c}.txt --extract {T}rename_chr{c}.txt --make-bed --threads 4 --memory 30000 --out {T}s1_chr{c}')
run(f'{P1} --bfile {T}s1_chr{c} --update-name {T}rename_chr{c}.txt --make-bed --threads 4 --memory 30000 --out {O}chr{c}')
for e in ['.bed', '.bim', '.fam', '.log', '.nosex']:
    if os.path.exists(T + f's1_chr{c}{e}'): os.remove(T + f's1_chr{c}{e}')
open(O + f'chr{c}.stats', 'w').write(f'{c}\t{len(b)}\t{len(hm)}\t{len(m)}\t{len(w)}\n')
print('DONE', c)
