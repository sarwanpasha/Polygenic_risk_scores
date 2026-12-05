#!/usr/bin/env python3
# 328 (2026-11-22, v2): fixed model per grid tool for the association cohorts (MESA, MHAS, U19), which have no case/control labels used here.
# Rule: for each tool x weights, the model chosen most often across the CV folds of the same-ancestry clinical-AD evaluations of 323
# (results/v2/auc/*.single.tsv, column 'chosen', outcome AD, tests of the same ancestry). Weights never evaluated (npadsp_BRAAK, uffAFR, uffAMR,
# uffEAS) take the choice of the same-ancestry full-ADSP AD weights (fa<anc>_AD) by grid position. Output results/v2/mm_choice.tsv
import pandas as pd, glob, os, collections, sys
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import TESTS
R = '/path/to/project/'
S = pd.concat([pd.read_csv(f, sep='\t') for f in glob.glob(R + 'results/v2/auc/*.single.tsv') if os.path.getsize(f) > 5])
S = S[(S.outcome == 'AD') & S.method.isin(['prsice2', 'lassosum2a', 'ldpred2g']) & (S.test != 'u19')]  # U19 left out: it is also an association cohort
S['anc'] = S.test.map(lambda t: TESTS[t]['anc'])
rows = []
for (m, w), g in S.groupby(['method', 'weights']):
    if not w.startswith(('fa', 'uff')): continue
    c = collections.Counter(x for ch in g.chosen for x in ch.split(','))
    top = c.most_common(1)[0]
    rows.append(dict(method=m, weights=w, column=top[0], n_folds=top[1], total_folds=sum(c.values()), tests=','.join(sorted(set(g.test))), source='own'))
D = pd.DataFrame(rows)
EXT = {'NHW': 'uffEUR', 'NHB': 'uffAFR', 'Hispanic': 'uffAMR', 'Asian': 'uffEAS'}
add = []
for m in ['prsice2', 'lassosum2a', 'ldpred2g']:
    for anc in ['NHW', 'NHB', 'Hispanic', 'Asian']:
        r = D[(D.method == m) & (D.weights == f'fa{anc}_AD')]
        if r.empty: continue
        for w in ['npadsp_BRAAK__' + anc, EXT[anc]]:
            if ((D.method == m) & (D.weights == w)).any(): continue
            add.append(dict(method=m, weights=w, column=r.column.iloc[0], n_folds=0, total_folds=0, tests='', source=f'fa{anc}_AD'))
D = pd.concat([D, pd.DataFrame(add)], ignore_index=True)
D.to_csv(R + 'results/v2/mm_choice.tsv', sep='\t', index=False); print(D.to_string())
