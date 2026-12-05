#!/usr/bin/env python3
# 300: scores MESA (4 groups) and MHAS with the full-ADSP weights (prefix fa; single-trait and multi-trait tools) plus comparators
# (ADSP all-autopsy Braak = neuropathology proxy; Uffelmann 2026 external AD GWAS of the matching ancestry), whole genome and without the APOE
# region (chr19:43.9-45.9 Mb). Ancestry matching: MESA White -> NHW, Black -> NHB, Hispanic -> Hispanic, Chinese -> Asian; MHAS, U19 -> Hispanic.
# Output prs/c7/mm/<method>/<weights>__<set>.<all|noAPOE>.tsv (IID + one column per model). Usage: 300_mm_score.py METHOD
import sys, os, glob, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import R, C, A, SST, MT
P2 = 'plink2'; M = sys.argv[1]; O = A + f'mm/{M}/'; os.makedirs(O, exist_ok=True)
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
SETS = {'mesa_NHW': ('NHW', C + 'mm/geno/mesa/all'), 'mesa_NHB': ('NHB', C + 'mm/geno/mesa/all'), 'mesa_Hispanic': ('Hispanic', C + 'mm/geno/mesa/all'),
        'mesa_Asian': ('Asian', C + 'mm/geno/mesa/all'), 'mhas': ('Hispanic', C + 'mm/geno/mhas/all'),
        'u19': ('Hispanic', C + 'mm/geno/u19_all'), 'u19_cu': ('Hispanic', C + 'mm/geno/u19_all')}
EXT = {'NHW': 'uffEUR', 'NHB': 'uffAFR', 'Hispanic': 'uffAMR', 'Asian': 'uffEAS'}
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-2000:] + r.stderr[-2000:])
    return r
def anc_of(n):
    if M in ('mtag', 'mtpgs', 'mrmash', 'mtpgsa', 'mrmasha', 'wmt'):
        mt = n.split('_')[1]; return MT[mt][0] if mt.startswith('fa') and mt in MT else None
    b = n.split('__')[0]
    if b.startswith('fa') and b in SST: return SST[b]['anc']
    if b == 'npadsp_BRAAK': return 'NHW*'   # neuropathology proxy (NHW autopsies), scored in every set
    if b in EXT.values(): return [g for g, e in EXT.items() if e == b][0]
    return None
if M in ('prscs', 'mtag'):
    names = sorted({os.path.basename(f).split('_pst_eff')[0] for f in glob.glob(A + 'prscs_out/*_pst_eff_a1_b0.5_phiauto_chr22.txt')})
    names = [n for n in names if (n.startswith('mtag_') if M == 'mtag' else not n.startswith('mtag_'))]
else:
    names = [os.path.basename(f)[:-len('.weights.tsv')] for f in glob.glob(A + f'{M}_w/*.weights.tsv')]
def load(n):
    if M in ('prscs', 'mtag'):
        L = [pd.read_csv(A + f'prscs_out/{n}_pst_eff_a1_b0.5_phiauto_chr{c}.txt', sep='\t', header=None, names=['chr', 'rsid', 'pos', 'A1', 'A2', 'BETA']) for c in range(1, 23)]
        w = pd.concat(L).merge(hm[['ID', 'rsid']], on='rsid'); return pd.DataFrame({'ID': w.ID.values, 'A1': w.A1.values, 'SCORE': w.BETA.values})
    w = pd.read_csv(A + f'{M}_w/{n}.weights.tsv', sep='\t', dtype={'ID': str})
    if 'BETA' in w and 'chr' in w: w = w[['ID', 'A1', 'BETA']]   # ldpred2 auto: ID chr pos38 A1 BETA
    return w
for n in sorted(names):
    g = anc_of(n)
    if g is None: continue
    w = load(n).drop_duplicates('ID'); w = w[w.ID.str.count(':') == 3]
    ch = w.ID.str.split(':').str[0].astype(int); pos = w.ID.str.split(':').str[1].astype(int); ap = (ch == 19) & (pos >= 43_900_000) & (pos <= 45_900_000)
    sc = list(w.columns[2:])
    for s, (sg, bed) in SETS.items():
        if g != 'NHW*' and g != sg: continue
        if not os.path.exists(f'{C}mm/{s}.keep'): continue
        for ver, ww in [('all', w), ('noAPOE', w[~ap])]:
            f = O + f'{n}__{s}.{ver}'
            if os.path.exists(f + '.tsv') and os.path.getmtime(f + '.tsv') > os.path.getmtime(__file__) - 1e9 and os.environ.get('MM_SKIP', '1') == '1': continue
            ww.to_csv(f + '.w', sep='\t', index=False)
            r = run(f'{P2} --bfile {bed} --keep {C}mm/{s}.keep --score {f}.w 1 2 header cols=+scoresums ignore-dup-ids --score-col-nums {'3' if len(sc) == 1 else f'3-{2 + len(sc)}'} --threads 4 --out {f}')
            x = pd.read_csv(f + '.sscore', sep='\t', dtype=str); iid = x['IID'] if 'IID' in x else x['#IID']
            cols = [c for c in x.columns if c.endswith('_SUM') and c != 'NAMED_ALLELE_DOSAGE_SUM']
            out = pd.DataFrame({'IID': iid}); 
            for c, nm in zip(cols, sc): out[nm] = x[c].astype(float)
            out.to_csv(f + '.tsv', sep='\t', index=False)
            lg = open(f + '.log').read(); used = [l.strip() for l in lg.split('\n') if 'variants processed' in l or 'score-file' in l]
            print('SCORED', M, n, s, ver, 'weights', len(ww), 'people', len(out), '|', ' '.join(used)[:200], flush=True)
            for e in ['.w', '.sscore']: os.remove(f + e)
