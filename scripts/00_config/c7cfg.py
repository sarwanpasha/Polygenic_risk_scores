# Configuration of the 7-cohort ancestry-matched chapter (ADSP-R5, U19, Framingham, WHI, MESA, GAPP Peru, HCHS/SOL).
# Training summary statistics (SST), test sets (TESTS), multi-trait sets (MT) and ancestry -> LD panel. Imported by all 15x/16x scripts.
import os
R = '/path/to/project/'; C = R + 'c7/'; A = R + 'prs/c7/'
LD = {'NHW': 'eur', 'NHB': 'afr', 'Asian': 'eas', 'Hispanic': 'amr', 'ALL': 'eur'}  # ALL = ADNI (mixed ancestry, mostly European)
ANC_LAB = {'NHW': 'non-Hispanic White', 'NHB': 'non-Hispanic Black', 'Asian': 'Asian', 'Hispanic': 'Hispanic', 'ALL': 'all ancestries'}
TR_LAB = {'MEM': 'memory', 'EXF': 'executive', 'LAN': 'language', 'AD': 'AD', '3MSE': '3MSE', 'SEVLT3': 'SEVLT learning', 'SEVLTR': 'SEVLT recall'}
SST = {}
def _add(name, anc, src, keep, label, kind, cohort):
    SST[name] = dict(anc=anc, src=src, keep=keep, label=label, binary=name.endswith('_AD') or kind == 'external', kind=kind, cohort=cohort)
for t in ['MEM', 'EXF', 'LAN']:
    _add(f'adspNHW_{t}', 'NHW', R + f'prs/sst/anc_adspNHW_cog_disj_{t}.agesex.tsv', R + 'data/anc/adspNHW_cog_disj.keep', f'ADSP NHW Set A {TR_LAB[t]}', 'cohort', 'ADSP')
    _add(f'adspHispanic_{t}', 'Hispanic', R + f'prs/sst/anc_adspHispanic_cog_disj_{t}.agesex.tsv', R + 'data/anc/adspHispanic_cog_disj.keep', f'ADSP Hispanic Set A {TR_LAB[t]}', 'cohort', 'ADSP')
    _add(f'fhsNHW_{t}', 'NHW', A + f'sst/fhsNHW_{t}.tsv', C + 'train/fhs_NHW_setA.keep', f'FHS Set A {TR_LAB[t]}', 'cohort', 'FHS')
    _add(f'mesaNHW_{t}', 'NHW', A + f'sst/mesaNHW_{t}.tsv', C + 'train/mesa_NHW.keep', f'MESA White {TR_LAB[t]}', 'cohort', 'MESA')
    _add(f'mesaNHB_{t}', 'NHB', A + f'sst/mesaNHB_{t}.tsv', C + 'train/mesa_NHB.keep', f'MESA Black {TR_LAB[t]}', 'cohort', 'MESA')
_add('adspNHW_AD', 'NHW', R + 'prs/sst/anc_adspNHW_ad_disj_AD.agesex.tsv', R + 'data/anc/adspNHW_ad_disj.keep', 'ADSP NHW Set A AD', 'cohort', 'ADSP')
_add('adspHispanic_AD', 'Hispanic', R + 'prs/sst/anc_adspHispanic_ad_disj_AD.agesex.tsv', R + 'data/anc/adspHispanic_ad_disj.keep', 'ADSP Hispanic Set A AD', 'cohort', 'ADSP')
_add('adspAsian_AD', 'Asian', R + 'prs/sst/anc_adspAsian_ad_disj_AD.agesex.tsv', R + 'data/anc/adspAsian_ad_disj.keep', 'ADSP Asian Set A AD', 'cohort', 'ADSP')
# 2026-12-04: ADSP African American (NHB) 70/30 split; 70% training GWAS (AD + cognition), tested in the 30% (adspNHB).
for t in ['MEM', 'EXF', 'LAN']:
    _add(f'adspNHB_{t}', 'NHB', R + f'prs/sst/anc_adspNHB_cog_s70_{t}.agesex.tsv', R + 'data/anc/adspNHB_cog_s70.keep', f'ADSP NHB 70% split {TR_LAB[t]}', 'cohort', 'ADSP')
_add('adspNHB_AD', 'NHB', R + 'prs/sst/anc_adspNHB_ad_s70_AD.agesex.tsv', R + 'data/anc/adspNHB_ad_s70.keep', 'ADSP NHB 70% split AD', 'cohort', 'ADSP')
# ADSP NHB: Set A cognition has 909 people (< 1,000) and no NHB AD-GWAS people remain outside Set B, so ADSP NHB is test only.
for g in ['NHW', 'NHB', 'Hispanic', 'Asian']:
    _add(f'whi{g}_3MSE', g, A + f'sst/whi{g}_3MSE.tsv', C + f'train/whi_{g}_setA.keep', f'WHI {ANC_LAB[g]} Set A 3MSE', 'cohort', 'WHI')
for t in ['SEVLT3', 'SEVLTR']:
    _add(f'hchsHispanic_{t}', 'Hispanic', A + f'sst/hchsHispanic_{t}.tsv', C + 'train/hchs_Hispanic.keep', f'HCHS/SOL {TR_LAB[t]}', 'cohort', 'HCHS/SOL')
_add('bell', 'NHW', R + 'prs/sst/bell.tsv', None, 'Bellenguez 2022 stage I (EUR)', 'external', 'external')
_add('eadb', 'NHW', R + 'prs/sst/eadb.tsv', None, 'EADB without UKB (EUR)', 'external', 'external')
_add('finngen', 'NHW', R + 'prs/sst/finngen.tsv', None, 'FinnGen R10 (EUR)', 'external', 'external')
_add('japan', 'Asian', R + 'prs/sst/japan.tsv', None, 'Japanese NCGG (EAS)', 'external', 'external')
# Uffelmann et al. 2026 Nature, PGC-ALZ3 (207_uff_prep.py; 23andMe removed). uffEUR = all European cohorts (includes the earlier
# PGC-ALZ / IGAP / ADSP cohorts, so it overlaps ADSP, ADNI and FHS); uffnewEUR = only cohorts new to PGC-ALZ3 (low overlap).
_add('uffEUR', 'NHW', R + 'prs/sst/uffEUR.tsv', None, 'Uffelmann 2026 PGC-ALZ3 (EUR)', 'external', 'external')
_add('uffnewEUR', 'NHW', R + 'prs/sst/uffnewEUR.tsv', None, 'Uffelmann 2026 new cohorts (EUR)', 'external', 'external')
_add('uffAFR', 'NHB', R + 'prs/sst/uffAFR.tsv', None, 'Uffelmann 2026 PGC-ALZ3 (AFR)', 'external', 'external')
_add('uffEAS', 'Asian', R + 'prs/sst/uffEAS.tsv', None, 'Uffelmann 2026 PGC-ALZ3 (EAS, incl. proxy)', 'external', 'external')
_add('uffAMR', 'Hispanic', R + 'prs/sst/uffAMR.tsv', None, 'Uffelmann 2026 PGC-ALZ3 (AMR)', 'external', 'external')
# Bellenguez et al. 2026 Nat Genet consensus meta-analysis (215_bl26_prep.py): ADGC, Bonn, CHARGE, EADB, EADI, FinnGen, GERAD, GR@ACE,
# PGC-ALZ (European). Includes ADGC and CHARGE, so it overlaps ADSP, ADNI and FHS (expected: a leakage check against Bellenguez 2022).
_add('bl26main', 'NHW', R + 'prs/sst/bl26main.tsv', None, 'Bellenguez 2026 main (EUR)', 'external', 'external')
_add('bl26noproxy', 'NHW', R + 'prs/sst/bl26noproxy.tsv', None, 'Bellenguez 2026 no proxy (EUR)', 'external', 'external')
_add('bl26nobb', 'NHW', R + 'prs/sst/bl26nobb.tsv', None, 'Bellenguez 2026 no biobank (EUR)', 'external', 'external')
# Pan-UK Biobank (Karczewski et al. 2025 Nat Genet; GWAS Catalog PMID 40968291), European GWAS of single cognitive traits of the UKB
# assessment centre and parental AD (proxy). No people shared with our cohorts. 224/225 scripts; ext/panukb/.
UKB = {'ukbPAIRS': 'UKB pairs matching (visual memory)', 'ukbPROSP': 'UKB prospective memory', 'ukbNUMMEM': 'UKB numeric memory',
       'ukbFI': 'UKB fluid intelligence', 'ukbRT': 'UKB reaction time', 'ukbFHAD_F': 'UKB father had AD (proxy)', 'ukbFHAD_M': 'UKB mother had AD (proxy)'}
for _n, _l in UKB.items():
    _add(_n, 'NHW', R + f'prs/sst/{_n}.tsv', None, _l, 'external_cog', 'UKB'); SST[_n]['binary'] = True
# ADSP NHW neuropathology (Braak) training GWAS (226-228): npadspA = Set A autopsies only; npadsp = all ADSP NHW autopsies (Set A + Set B).
for _s, _sl in [('npadspA', 'ADSP NHW Set A'), ('npadsp', 'ADSP NHW all autopsies')]:
    _add(f'{_s}_BRAAK', 'NHW', A + f'sst/{_s}_BRAAK.tsv', C + f'train/{_s}.keep', f'{_sl} Braak (0-6)', 'neuropath', 'ADSP')
    _add(f'{_s}_B56', 'NHW', A + f'sst/{_s}_B56.tsv', C + f'train/{_s}.keep', f'{_sl} Braak V-VI', 'neuropath', 'ADSP')
# Leakage-free (MetaSubtract) versions of the external AD GWAS that overlap a test set (229_metasubtract.py); each only in its own test set.
LF_LAB = {'uffEUR': 'Uffelmann 2026 (EUR)', 'bl26main': 'Bellenguez 2026 main', 'bl26noproxy': 'Bellenguez 2026 no proxy', 'bl26nobb': 'Bellenguez 2026 no biobank'}
for _g, _gl in LF_LAB.items():
    for _t, _tl in [('adspNHW', 'ADSP'), ('fhsNHW', 'FHS'), ('adniNHW', 'ADNI')]:
        _add(f'lf_{_g}_{_t}', 'NHW', R + f'prs/sst/lf_{_g}_{_t}.tsv', None, f'{_gl}, {_tl} test people subtracted', 'external', 'external')
        SST[f'lf_{_g}_{_t}']['tests'] = [_t]; SST[f'lf_{_g}_{_t}']['lf_of'] = _g
LEAK = {('uffEUR', 'adspNHW'), ('uffEUR', 'adniNHW'), ('uffEUR', 'fhsNHW')} | {(g, t) for g in ['bl26main', 'bl26noproxy', 'bl26nobb'] for t in ['adspNHW', 'adniNHW', 'fhsNHW']}
# new-cohort GWAS (set -> traits) run by 156_c7_gwas.sh; name of resulting SST = <prefix>_<trait>
GWAS = {'fhs_NHW_setA': ('fhs', 'fhsNHW', ['MEM', 'EXF', 'LAN']), 'mesa_NHW': ('mesa', 'mesaNHW', ['MEM', 'EXF', 'LAN']),
        'mesa_NHB': ('mesa', 'mesaNHB', ['MEM', 'EXF', 'LAN']), 'hchs_Hispanic': ('hchs', 'hchsHispanic', ['SEVLT3', 'SEVLTR'])}
for g in ['NHW', 'NHB', 'Hispanic', 'Asian']: GWAS[f'whi_{g}_setA'] = ('whi', f'whi{g}', ['MMSE3'])
def gwas_trait_name(t): return '3MSE' if t == 'MMSE3' else t
TESTS = {}
def _t(name, anc, pheno, apoe, pcs, bed, label, cohort):
    TESTS[name] = dict(anc=anc, pheno=pheno, apoe=apoe, pcs=pcs, bed=bed, label=label, cohort=cohort)
GG = R + 'geno/groups/'
_t('adspNHW', 'NHW', R + 'data/groups/adsp_NHW_test.tsv', GG + 'adsp_NHW_apoe.raw', GG + 'adsp_NHW_pca.eigenvec', R + 'prs/anc/hm3geno/adsp_NHW_test', 'ADSP NHW Set B', 'ADSP')
_t('adspNHB', 'NHB', R + 'data/groups/adsp_NHB_test.tsv', GG + 'adsp_NHB_apoe.raw', GG + 'adsp_NHB_pca.eigenvec', C + 'hm3geno/adsp_NHB_test', 'ADSP NHB Set B', 'ADSP')
_t('adspNHA', 'Asian', R + 'data/groups/adsp_NHA_test.tsv', GG + 'adsp_NHA_apoe.raw', GG + 'adsp_NHA_pca.eigenvec', R + 'prs/anc/hm3geno/adsp_NHA_test', 'ADSP Asian Set B', 'ADSP')
_t('adspCH', 'Hispanic', R + 'data/groups/adsp_CH_test.tsv', GG + 'adsp_CH_apoe.raw', GG + 'adsp_CH_pca.eigenvec', R + 'prs/anc/hm3geno/adsp_CH_test', 'ADSP Caribbean Hispanic Set B', 'ADSP')
_t('adspHB', 'Hispanic', R + 'data/groups/adsp_HB_test.tsv', GG + 'adsp_HB_apoe.raw', GG + 'adsp_HB_pca.eigenvec', C + 'hm3geno/adsp_HB_test', 'ADSP Hispanic Black Set B', 'ADSP')
_t('u19', 'Hispanic', R + 'data/final/u19_setB.tsv', R + 'data/final/u19_apoe.raw', R + 'geno/u19/pca.eigenvec', R + 'prs/hm3geno/u19_setB_bed', 'U19 Set B (Caribbean Hispanic)', 'U19')
_t('fhsNHW', 'NHW', C + 'test/fhs_NHW_setB.tsv', C + 'test/fhs_NHW_setB.apoe', C + 'test/fhs_NHW_setB.pca.eigenvec', C + 'hm3geno/fhs_NHW_setB', 'FHS Set B', 'FHS')
for g in ['NHW', 'NHB', 'Hispanic', 'Asian']:
    _t(f'whi{g}', g, C + f'test/whi_{g}_setB.tsv', C + f'test/whi_{g}_setB.apoe', C + f'test/whi_{g}_setB.pca.eigenvec', C + f'hm3geno/whi_{g}_setB', f'WHI {ANC_LAB[g]} Set B', 'WHI')
_t('gapp', 'Hispanic', C + 'test/gapp_Hispanic.tsv', C + 'test/gapp_Hispanic.apoe', C + 'test/gapp_Hispanic.pca.eigenvec', C + 'hm3geno/gapp_Hispanic', 'GAPP Peru', 'GAPP')
# WHICAP Hispanic (250a/250b): TOPMed-imputed array (MEGA_MERGE, R2 >= 0.8), self-reported Hispanic; people in chapter-13 training sets (ID map + KING) removed
_t('whicap', 'Hispanic', C + 'test/whicap_Hispanic.tsv', C + 'test/whicap_Hispanic.apoe', C + 'test/whicap_Hispanic.pca.eigenvec', C + 'hm3geno/whicap_Hispanic', 'WHICAP Hispanic', 'WHICAP')
MT = {'adspNHW': ('NHW', ['MEM', 'EXF', 'LAN'], R + 'data/anc/adspNHW_cog_disj.pheno', 'ADSP NHW Set A cognition'),
      'adspHispanic': ('Hispanic', ['MEM', 'EXF', 'LAN'], R + 'data/anc/adspHispanic_cog_disj.pheno', 'ADSP Hispanic Set A cognition'),
      'fhsNHW': ('NHW', ['MEM', 'EXF', 'LAN'], C + 'train/fhs_NHW_setA.pheno', 'FHS Set A cognition'),
      'mesaNHW': ('NHW', ['MEM', 'EXF', 'LAN'], C + 'train/mesa_NHW.pheno', 'MESA White cognition'),
      'mesaNHB': ('NHB', ['MEM', 'EXF', 'LAN'], C + 'train/mesa_NHB.pheno', 'MESA Black cognition'),
      'hchsHispanic': ('Hispanic', ['SEVLT3', 'SEVLTR'], C + 'train/hchs_Hispanic.pheno', 'HCHS/SOL SEVLT')}
# ADNI (diagnosis file; 182_adni_build.py). Test sets: ADNI NHW / NHB / Hispanic / Asian (AD case/control). Training: ADNI NHW only,
# one training set per non-ADNI NHW test set = ADNI NHW minus its duplicates with that test set (c7/adni/subsets2.tsv); cognition (MEM,
# EXF, LAN) and AD GWAS. ADNI training is tested only in the listed (non-ADNI NHW) test sets.
MT_TESTS = {}
for g in ['NHW', 'NHB', 'Hispanic', 'Asian']:
    _t(f'adni{g}', g, C + f'test/adni_{g}.tsv', C + f'test/adni_{g}.apoe', C + f'test/adni_{g}.pca.eigenvec', C + f'hm3geno/adni_{g}', f'ADNI {ANC_LAB[g]}', 'ADNI')
if os.path.exists(C + 'adni/subsets2.tsv'):
    for _l in open(C + 'adni/subsets2.tsv').read().strip().split('\n')[1:]:
        _sub, _tests = _l.split('\t')[:2]; _tests = _tests.split(',')
        for t in ['MEM', 'EXF', 'LAN']:
            _add(f'adni{_sub}_{t}', 'NHW', A + f'sst/adni{_sub}_{t}.tsv', C + f'train/adni_{_sub}cog.keep', f'ADNI NHW {TR_LAB[t]}', 'cohort', 'ADNI')
            SST[f'adni{_sub}_{t}']['tests'] = _tests
        _add(f'adni{_sub}_AD', 'NHW', A + f'sst/adni{_sub}_AD.tsv', C + f'train/adni_{_sub}ad.keep', 'ADNI NHW AD', 'cohort', 'ADNI')
        SST[f'adni{_sub}_AD']['tests'] = _tests
        GWAS[f'adni_{_sub}cog'] = ('adni', f'adni{_sub}', ['MEM', 'EXF', 'LAN'])
        GWAS[f'adni_{_sub}ad'] = ('adni', f'adni{_sub}', ['AD'])
        MT[f'adni{_sub}'] = ('NHW', ['MEM', 'EXF', 'LAN'], C + f'train/adni_{_sub}cog.pheno', 'ADNI NHW cognition')
        MT_TESTS[f'adni{_sub}'] = _tests
def sst_test_ok(n, t):
    s = SST[n]; return t in s['tests'] if 'tests' in s else TESTS[t]['anc'] == s['anc']
def mt_test_ok(st, t):
    return t in MT_TESTS[st] if st in MT_TESTS else TESTS[t]['anc'] == MT[st][0]
def exists_sst(n): return os.path.exists(A + f'sst/{n}.tsv')
def exists_test(t): return os.path.exists(TESTS[t]['pheno']) and os.path.exists(TESTS[t]['bed'] + '.bed')
def pairs(single=True):
    """(sst, test) pairs: same ancestry; both available."""
    out = []
    for n, s in SST.items():
        if not exists_sst(n): continue
        for t, d in TESTS.items():
            if sst_test_ok(n, t) and exists_test(t): out.append((n, t))
    return out

# Full ADSP (Set A + Set B) training (290/294/295): every ancestry; ADSP people related (KING >= 0.177) to anyone
# in an external test cohort removed before the GWAS. Tested only in the non-ADSP test sets of the same ancestry. Asian cognition (N 573) not run.
FA_TESTS = {'NHW': ['fhsNHW', 'whiNHW', 'adniNHW'], 'NHB': ['whiNHB', 'adniNHB'], 'Hispanic': ['u19', 'whiHispanic', 'gapp', 'whicap', 'adniHispanic'],
            'Asian': ['whiAsian', 'adniAsian']}
for _g, _ts in FA_TESTS.items():
    _add(f'fa{_g}_AD', _g, A + f'sst/fa{_g}_AD.tsv', R + f'data/fa/fa{_g}_ad.keep', f'ADSP {ANC_LAB[_g]} full AD', 'cohort', 'ADSP'); SST[f'fa{_g}_AD']['tests'] = _ts
    if _g == 'Asian': continue
    for t in ['MEM', 'EXF', 'LAN']:
        _add(f'fa{_g}_{t}', _g, A + f'sst/fa{_g}_{t}.tsv', R + f'data/fa/fa{_g}_cog.keep', f'ADSP {ANC_LAB[_g]} full {TR_LAB[t]}', 'cohort', 'ADSP'); SST[f'fa{_g}_{t}']['tests'] = _ts
    MT[f'fa{_g}'] = (_g, ['MEM', 'EXF', 'LAN'], R + f'data/fa/fa{_g}_cog.pheno', f'ADSP {ANC_LAB[_g]} full cognition'); MT_TESTS[f'fa{_g}'] = _ts

# 317 (2026-11-19): multi-trait sets with AD as a fourth trait (AD + memory + executive + language); aliases of the existing GWAS (see 317_mt_adcog_prep.py)
MT['faNHWadcog'] = ('NHW', ['AD', 'MEM', 'EXF', 'LAN'], R + 'data/mtad/faNHWadcog.pheno', 'ADSP NHW full AD + cognition'); MT_TESTS['faNHWadcog'] = ['fhsNHW', 'whiNHW', 'adniNHW']
MT['adspNHWadcog'] = ('NHW', ['AD', 'MEM', 'EXF', 'LAN'], R + 'data/mtad/adspNHWadcog.pheno', 'ADSP NHW Set A AD + cognition'); MT_TESTS['adspNHWadcog'] = ['adspNHW']
