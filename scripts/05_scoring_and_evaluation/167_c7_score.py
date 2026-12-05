#!/usr/bin/env python3
# 7-cohort chapter: scores every weight set of one method in every same-ancestry test set (HM3 variants), with and without the
# APOE region (chr19:43.9-45.9 Mb). Output prs/c7/<method>/<weights>__<test>.<all|noAPOE>.tsv (IID + one column per model).
# Usage: 167_c7_score.py METHOD   (prscs ldpred2 lassosum2 sbayesrc megaprs mtag mtpgs mrmash)
import sys, os, glob, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
P2 = 'plink2'; M = sys.argv[1]
hm = pd.read_csv(R + 'ref/hm3_common.tsv', sep='\t', dtype={'ID': str})
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-2000:] + r.stderr[-2000:])
def weight_sets():
    """name -> ancestry for the weights of this method"""
    if M in ('prscs', 'mtag'):
        names = sorted({os.path.basename(f).split('_pst_eff')[0] for f in glob.glob(A + 'prscs_out/*_pst_eff_a1_b0.5_phiauto_chr22.txt')})
        names = [n for n in names if (n.startswith('mtag_') if M == 'mtag' else not n.startswith('mtag_'))]
    else:
        names = [os.path.basename(f)[:-len('.weights.tsv')] for f in glob.glob(A + f'{M}_w/*.weights.tsv')]
    out = {}
    for n in names:
        base = n.split('__')[0]
        if not n.split('_')[1 if M in ('mtag', 'mtpgs', 'mrmash', 'mtpgsa', 'mrmasha', 'wmt') else 0].startswith(tuple(os.environ.get('ONLY', '').split(','))): continue
        if M in ('mtag', 'mtpgs', 'mrmash', 'mtpgsa', 'mrmasha', 'wmt'): mt = n.split('_')[1]; out[n] = [t for t in TESTS if mt_test_ok(mt, t)]
        elif base in SST: out[n] = [t for t in TESTS if sst_test_ok(base, t)]
    return out
def load(n):
    if M in ('prscs', 'mtag'):
        L = [pd.read_csv(A + f'prscs_out/{n}_pst_eff_a1_b0.5_phiauto_chr{c}.txt', sep='\t', header=None, names=['chr', 'rsid', 'pos', 'A1', 'A2', 'BETA']) for c in range(1, 23)]
        w = pd.concat(L).merge(hm[['ID', 'rsid']], on='rsid'); return pd.DataFrame({'ID': w.ID.values, 'A1': w.A1.values, 'SCORE': w.BETA.values})
    w = pd.read_csv(A + f'{M}_w/{n}.weights.tsv', sep='\t', dtype={'ID': str})
    if M == 'ldpred2': w = w[['ID', 'A1', 'BETA']].rename(columns={'BETA': 'SCORE'})
    return w
O = A + M + '/'; os.makedirs(O, exist_ok=True); summ = []
for n, anc in sorted(weight_sets().items()):
    try: w = load(n)
    except Exception as e: summ.append(dict(method=M, name=n, status='missing ' + repr(e)[:200])); continue
    w = w.drop_duplicates('ID'); ref = w.ID.str.split(':').str[2]; wc = [c for c in w.columns if c not in ('ID', 'A1')]
    ch = w.ID.str.split(':').str[0].astype(int); pos = w.ID.str.split(':').str[1].astype(int)
    apoe = ((ch == 19) & (pos >= 43_900_000) & (pos <= 45_900_000)).values
    for te, td in TESTS.items():
        if te not in anc or not exists_test(te): continue
        for ver in ['all', 'noAPOE']:
            fo = O + f'{n}__{te}.{ver}.tsv'
            if os.path.exists(fo): continue
            S = pd.DataFrame({c: np.where(w.A1.values == ref.values, w[c].values, -w[c].values) for c in wc})
            if ver == 'noAPOE': S.loc[apoe, :] = 0
            S.insert(0, 'REF', ref.values); S.insert(0, 'ID', w.ID.values)
            f = O + f'work_{n}__{te}.{ver}.weights.tsv'; S.to_csv(f, sep='\t', index=False)
            cnum = '3' if S.shape[1] == 3 else f'3-{S.shape[1]}'
            RF = f' --read-freq {C}geno/adni/tmp/allfreq.afreq' if sum(1 for _ in open(td['bed'] + '.fam')) < 50 and td['cohort'] == 'ADNI' else ''  # < 50 people (ADNI Asian)
            run(f'{P2} --bfile {td["bed"]} --score {f} 1 2 header cols=+scoresums --score-col-nums {cnum}{RF} --threads 16 --memory 100000 --out {O}work_{n}__{te}.{ver}')
            sc = pd.read_csv(O + f'work_{n}__{te}.{ver}.sscore', sep='\t', dtype={'IID': str})
            out = pd.DataFrame({'IID': sc.IID.values})
            for i, c in enumerate(wc, 1):
                cn = next((x for x in (f'{c}_SUM', f'SCORE{i}_SUM') if x in sc.columns), None)
                out[c] = sc[cn].values if cn else sc[f'SCORE{i}_AVG'].values * sc['ALLELE_CT'].values
            out.to_csv(fo, sep='\t', index=False)
            for x in glob.glob(O + f'work_{n}__{te}.{ver}*'): os.remove(x)
        summ.append(dict(method=M, name=n, test=te, n_weights=len(w), n_models=len(wc), n_apoe_region=int(apoe.sum()), status='ok')); print(summ[-1], flush=True)
pd.DataFrame(summ).to_csv(O + 'SCORE_SUMMARY.tsv', sep='\t', index=False); print('DONE', M)
