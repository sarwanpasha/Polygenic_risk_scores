#!/usr/bin/env python3
# 306: COPY of 151_c7_geno.py for MESA and MHAS test genotypes with variant IDs chr:pos:allele1:allele2 in ASCII-sorted
# allele order (plink2 $1:$2), which is the order of ref/hm3_common.ids. 151 used chr:pos:ref:alt, so only HM3 variants with ref < alt matched (~49%).
# Outputs under c7/mm/geno/<cohort>/ (originals untouched). Usage: 306_mm_geno.py mesa|mhas|whi CHR (whi: used by 310 to rebuild the WHI sets)
# Original header: 7-cohort chapter, step 1:
# Read-only on sources; outputs under c7/geno/<cohort>/. Usage: 151_c7_geno.py COHORT CHR   (COHORT: fhs whi mesa gapp hchs)
#  fhs  : Framingham SHARe 550K array, imputed and lifted to GRCh38 (NotBackedUp/New_QC_user/Framingham/collaborator/Merged/all_chr_merged_FHS,
#         7,047 people; the TopMed_Imputation run in that folder has only ~2,000 typed SNPs on chr22 and few R2>=0.8 HM3 variants, so it is not used)
#  whi  : WHI SHARe/WHIMS/GARNET/LLS TOPMed-imputed pgen (WHI/analysis/imputed_plink/<s>), R2 >= 0.8, per sub-study
#  mesa : MESA TOPMed-imputed dosages (GT_ADMIX/MESA/TOPMED_oct_2024/chr_N.zip, streamed), R2 >= 0.8
#  gapp : GAPP WGS r6 (QC'd plink, NotBackedUp/New_QC_user/GAPP/all_chr_merged), matched to HM3 by position + alleles
#  hchs : HCHS/SOL Omni2.5 array (hg19, TOP strand), matched to HM3 by hg19 position + alleles (strand-flipped where needed)
# Dosages are converted to hard calls (PLINK 2 default hard-call threshold) for the .bed used by GWAS and scoring.
# APOE: rs429358 (19:44908684:T:C) and rs7412 (19:44908822:C:T) dosages saved for chr19 (e4 count = rs429358 C dosage).
import sys, os, subprocess, pandas as pd, numpy as np
G = '/path/to/lab/'; R = G + 'project/'; C = R + 'c7/'
P2 = 'plink2'; P1 = 'plink'
BC = '/path/to/apps/2404/BCFTOOLS.10/bcftools-1.18/bcftools'
co, c = sys.argv[1], int(sys.argv[2]); O = C + f'mm/geno/{co}/'; T = O + 'tmp/'; os.makedirs(T, exist_ok=True)
APOE = ['19:44908684:C:T', '19:44908822:C:T']   # 306: sorted-allele IDs
def run(cmd):
    print('RUN', cmd[:300], flush=True); r = subprocess.run(cmd, shell=True, capture_output=True, text=True, executable='/bin/bash')
    if r.returncode: raise RuntimeError(cmd + '\n' + r.stdout[-3000:] + r.stderr[-3000:])
    return r.stdout
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
hm = hm[hm.chr == c]
ids = T + f'hm3_chr{c}.ids'
with open(ids, 'w') as f: f.write('\n'.join(hm.ID.tolist() + (APOE if c == 19 else [])) + '\n')
def finish(src_flag, tag=''):
    """pgen/bed source -> HM3 bed (+ APOE raw on chr19)."""
    out = O + f'chr{c}{tag}'
    run(f'{P2} {src_flag} --extract {ids} --make-bed --threads 8 --memory 50000 --out {out}_all')
    if c == 19:
        run(f'{P2} {src_flag} --extract {ids} --export A --threads 8 --memory 50000 --out {O}apoe{tag} --snps {",".join(APOE)} || true')
    run(f'{P2} --bfile {out}_all --extract {T}hm3only_chr{c}.ids --make-bed --threads 8 --memory 50000 --out {out}')
    for e in ['.bed', '.bim', '.fam', '.log']:
        if os.path.exists(f'{out}_all{e}'): os.remove(f'{out}_all{e}')
open(T + f'hm3only_chr{c}.ids', 'w').write('\n'.join(hm.ID) + '\n')
def match_bim(bim, poscol, flip_ok):
    """map array/WGS variants to HM3 IDs by chr + position + allele set; returns rename, flip lists and pos38 map"""
    b = pd.read_csv(bim, sep=r'\s+', header=None, names=['chr', 'snp', 'cm', 'pos', 'a1', 'a2'], dtype={'snp': str, 'chr': str})
    b = b[b.chr.isin([str(c), f'chr{c}'])]
    h = hm[['ID', poscol, 'a0', 'a1']].rename(columns={poscol: 'pos', 'a0': 'h0', 'a1': 'h1'})
    m = b.merge(h, on='pos')
    comp = str.maketrans('ACGT', 'TGCA')
    same = ((m.a1 == m.h0) & (m.a2 == m.h1)) | ((m.a1 == m.h1) & (m.a2 == m.h0))
    fl = m.a1.str.translate(comp); f2 = m.a2.str.translate(comp)
    flp = ((fl == m.h0) & (f2 == m.h1)) | ((fl == m.h1) & (f2 == m.h0))
    amb = ((m.h0 + m.h1).isin(['AT', 'TA', 'CG', 'GC']))
    keep = (same | (flp & flip_ok)) & ~amb
    m = m[keep].copy(); m['flip'] = ~same[keep] & flp[keep]
    m = m.drop_duplicates('snp', keep=False).drop_duplicates('ID', keep=False)
    m[['snp', 'ID']].to_csv(T + f'rename_chr{c}.txt', sep='\t', header=False, index=False)
    m.loc[m.flip, 'snp'].to_csv(T + f'flip_chr{c}.txt', header=False, index=False)
    m[['ID']].assign(p=hm.set_index('ID').loc[m.ID, 'pos38'].values).to_csv(T + f'pos38_chr{c}.txt', sep='\t', header=False, index=False)
    print('matched', len(m), 'of', len(b), 'flipped', int(m.flip.sum()), flush=True)
    return m
if False:
    pass
elif co == 'whi':
    for s in ['share', 'whims', 'garnet', 'lls']:
        pf = G + f'WHI/analysis/imputed_plink/{s}/chr{c}'
        run(f'{P2} --pfile {pf} --extract-if-info "R2 >= 0.8" --output-chr 26 --set-all-var-ids @:#:\\$1:\\$2 --new-id-max-allele-len 500 '
            f'--make-pgen --threads 8 --memory 50000 --out {T}{s}_chr{c}')
        finish(f'--pfile {T}{s}_chr{c}', tag='_' + s); [os.remove(T + f'{s}_chr{c}{e}') for e in ['.pgen', '.pvar', '.psam']]
elif co == 'mhas':
    v = G + f'GT_ADMIX/MHAS_imputation/JAN2022/TOPMed_imputation_sept2022/vcf_files/chr{c}.dose.vcf.gz'
    run(f'{P2} --vcf {v} dosage=DS --extract-if-info "R2>=0.8" --hard-call-threshold 0.4999 --output-chr 26 --set-all-var-ids @:#:\\$1:\\$2 --new-id-max-allele-len 500 --max-alleles 2 --make-pgen --threads 8 --memory 50000 --out {T}m_chr{c}')
    finish(f'--pfile {T}m_chr{c}'); [os.remove(T + f'm_chr{c}{e}') for e in ('.pgen', '.pvar', '.psam')]
elif co == 'mesa':
    z = G + f'GT_ADMIX/MESA/TOPMED_oct_2024/chr_{c}.zip'; pw = open(G + 'GT_ADMIX/MESA/TOPMED_oct_2024/PASSWORD.txt').read().strip()
    inner = [l.split()[-1] for l in run(f'unzip -l {z}').splitlines() if l.strip().endswith('dose.vcf.gz')][0]
    tg = T + f'tg_chr{c}.txt'; pd.DataFrame({'c': f'chr{c}', 'p': hm.pos38}).to_csv(tg, sep='\t', header=False, index=False)
    if c == 19: open(tg, 'a').write('chr19\t44908684\nchr19\t44908822\n')
    run(f"unzip -P '{pw}' -p {z} {inner} | {BC} view -T {tg} -i 'INFO/R2>=0.8' -Oz -o {T}hm3_chr{c}.vcf.gz")
    run(f'{P2} --vcf {T}hm3_chr{c}.vcf.gz dosage=DS --hard-call-threshold 0.4999 --output-chr 26 --set-all-var-ids @:#:\\$1:\\$2 --new-id-max-allele-len 500 --make-pgen --threads 8 --memory 50000 --out {T}imp_chr{c}')
    finish(f'--pfile {T}imp_chr{c}'); [os.remove(T + f'imp_chr{c}{e}') for e in ['.pgen', '.pvar', '.psam']]; os.remove(T + f'hm3_chr{c}.vcf.gz')
elif co in ('gapp', 'hchs', 'fhs'):
    src = G + ('NotBackedUp/New_QC_user/GAPP/all_chr_merged' if co == 'gapp' else 'NotBackedUp/New_QC_user/Framingham/collaborator/Merged/all_chr_merged_FHS' if co == 'fhs' else
               'GT_ADMIX/scripts/dbGAP_SRAtoolkit/HSOL/phg000663.v2.HCHS_SOL_Hisp.genotype-calls-matrixfmt.c2/subject_level_PLINK/SOL_TOP_subject_level_filtered_c2')
    if co in ('gapp', 'fhs') and c == 19:  # APOE from WGS / imputed
        b = pd.read_csv(src + '.bim', sep=r'\s+', header=None, dtype=str)
        a = b[(b[0].isin(['19', 'chr19'])) & (b[3].isin(['44908684', '44908822']))][1]
        if len(a):
            a.to_csv(T + 'apoe_snps.txt', header=False, index=False)
            run(f'{P1} --bfile {src} --extract {T}apoe_snps.txt --recode A --out {O}apoe')
        elif co == 'fhs':  # not in the imputed SHARe set: take rs429358/rs7412 dosages from the TOPMed run of the same array
            v = G + 'NotBackedUp/New_QC_user/Framingham/TopMed_Imputation/chr19/chr19.dose.vcf.gz'
            run(f'{P2} --vcf {v} dosage=DS --chr 19 --from-bp 44908600 --to-bp 44908900 --output-chr 26 --set-all-var-ids @:#:\\$1:\\$2 --new-id-max-allele-len 1000 '
                f'--make-pgen --out {T}apoe_tm && {P2} --pfile {T}apoe_tm --export A --out {O}apoe && grep -E "44908684|44908822" {T}apoe_tm.pvar > {O}apoe_info.txt')
    m = match_bim(src + '.bim', 'pos19' if co == 'hchs' else 'pos38', flip_ok=(co == 'hchs'))
    run(f'{P1} --bfile {src} --chr {c} --extract {T}rename_chr{c}.txt --make-bed --threads 8 --memory 50000 --out {T}s1_chr{c}')
    fl = f'--flip {T}flip_chr{c}.txt' if os.path.getsize(T + f'flip_chr{c}.txt') > 0 else ''
    run(f'{P1} --bfile {T}s1_chr{c} {fl} --update-name {T}rename_chr{c}.txt --make-bed --threads 8 --memory 50000 --out {T}s2_chr{c}')
    run(f'{P1} --bfile {T}s2_chr{c} --update-map {T}pos38_chr{c}.txt --make-bed --threads 8 --memory 50000 --out {T}s3_chr{c}')
    run(f'{P1} --bfile {T}s3_chr{c} --make-bed --threads 8 --memory 50000 --out {O}chr{c}')
    for s in ['s1', 's2', 's3']:
        for e in ['.bed', '.bim', '.fam', '.log', '.nosex']:
            if os.path.exists(T + f'{s}_chr{c}{e}'): os.remove(T + f'{s}_chr{c}{e}')
print('DONE', co, c)
