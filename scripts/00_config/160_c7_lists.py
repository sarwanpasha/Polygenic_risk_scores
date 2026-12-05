#!/usr/bin/env python3
# 7-cohort chapter: writes the task lists of each stage from c7cfg (only items whose inputs exist). Usage: 160_c7_lists.py STAGE
#   gwas  : c7/gwas_tasks.txt (set cohort chr)
#   fit   : prs/c7/tasks/{prscs,fit,pairs,mt}.txt
#   auc   : prs/c7/tasks/auc.txt (method weights test) from existing score files
import sys, os, glob
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
st = sys.argv[1]; T = A + 'tasks/'; os.makedirs(T, exist_ok=True)
ONLY = tuple(os.environ.get('ONLY', '').split(','))  # one prefix or a comma-separated list  # optional name prefix (e.g. adni): fits of new training sets only; C+T pairs / wMT with a new training or test set
if st == 'gwas':
    L = [f'{s} {co} {c}' for s, (co, pre, tr) in GWAS.items() if os.path.exists(C + f'train/{s}.pheno') for c in range(1, 23)]
    open(C + 'gwas_tasks.txt', 'w').write('\n'.join(L) + '\n'); print('gwas tasks', len(L))
elif st == 'fit':
    S = [n for n in SST if exists_sst(n) and n.startswith(ONLY)]
    open(T + 'prscs.txt', 'w').write(''.join(f'{n} {c} {LD[SST[n]["anc"]]}\n' for n in S for c in range(1, 23)))
    open(T + 'fit.txt', 'w').write(''.join(f'{n} {LD[SST[n]["anc"]]}\n' for n in S))
    P = [p for p in pairs() if p[0].startswith(ONLY) or p[1].startswith(ONLY)]; open(T + 'pairs.txt', 'w').write(''.join(f'{n} {t}\n' for n, t in P))
    mt = [s for s, (anc, tr, ph, lab) in MT.items() if all(exists_sst(f'{s}_{t}') for t in tr) and os.path.exists(ph)]
    mt_all = mt; mt = [x for x in mt if x.startswith(ONLY)]
    open(T + 'mt.txt', 'w').write('\n'.join(mt) + '\n')
    with open(A + 'mt_sets.tsv', 'w') as f:
        f.write('set\tld\tpheno\tpheno_cols\tsst\n')
        for s in mt_all: anc, tr, ph, lab = MT[s]; f.write(f'{s}\t{LD[anc]}\t{ph}\t{",".join(tr)}\t{",".join(f"{s}_{t}" for t in tr)}\n')
    open(T + 'mtpgs.txt', 'w').write(''.join(f'{s} {k} {c}\n' for s in mt for k in range(len(MT[s][1])) for c in range(1, 23)))
    open(T + 'mrmash.txt', 'w').write(''.join(f'{s} {c}\n' for s in mt for c in range(1, 23)))
    wt = [(s, t) for s in mt_all for t, d in TESTS.items() if mt_test_ok(s, t) and exists_test(t) and (s.startswith(ONLY) or t.startswith(ONLY))]
    open(T + 'wmt.txt', 'w').write(''.join(f'{s} {t}\n' for s, t in wt))
    print('sst', len(S), 'prscs tasks', len(S) * 22, 'pairs', len(P), 'mt sets', mt, 'wmt', len(wt))
elif st == 'auc':
    L = []
    for M in ['prscs', 'ldpred2', 'lassosum2', 'sbayesrc', 'megaprs', 'ct', 'prsice', 'mtag', 'mtpgs', 'mrmash', 'wmt']:
        for f in glob.glob(A + f'{M}/*__*.all.tsv'):
            b = os.path.basename(f)[:-len('.all.tsv')]; w, t = b.split('__')
            if os.path.exists(A + f'{M}/{b}.noAPOE.tsv') and not os.path.exists(R + f'results/c7/{M}/{b}.models.tsv'): L.append(f'{M} {w} {t}')
    for s in [s for s, (anc, tr, ph, lab) in MT.items() if all(exists_sst(f'{s}_{t}') for t in tr)]:
        for t, d in TESTS.items():
            if not mt_test_ok(s, t) or not exists_test(t): continue
            if all(os.path.exists(A + f'prscs/{s}_{tr}__{t}.noAPOE.tsv') for tr in MT[s][1]) and not os.path.exists(R + f'results/c7/mps/mps_{s}__{t}.models.tsv'):
                L.append(f'mps mps_{s} {t}')
    open(T + 'auc.txt', 'w').write('\n'.join(L) + '\n'); print('auc tasks', len(L))
