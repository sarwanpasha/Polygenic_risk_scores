#!/usr/bin/env python3
# Check whether each multi-trait method gives distinct target-specific scores (AD, MEM, EXF, LAN):
# Pearson correlation between target scores within each (tool, set, test). Read-only. Output results/v2/mt_target_cor.tsv
import glob, re, os, itertools, pandas as pd
R = '/path/to/project/'
rows = []
for d, tool in [('mtag','mtag'),('wmt','wmt'),('mtpgsa','mtpgsa'),('mtpgs','mtpgs'),('mrmasha','mrmasha'),('mrmash','mrmash')]:
    G = {}
    for f in glob.glob(R + f'prs/c7/{d}/{tool}_*__*.all.tsv'):
        m = re.match(rf'{tool}_(.+)_(AD|MEM|EXF|LAN)__(.+)\.all\.tsv$', os.path.basename(f))
        if m: G.setdefault((m.group(1), m.group(3)), {})[m.group(2)] = f
    for (st, te), fs in sorted(G.items()):
        if len(fs) < 2: continue
        S = None
        for t, f in fs.items():
            x = pd.read_csv(f, sep='\t').iloc[:, :2]; x.columns = ['IID', t]
            S = x if S is None else S.merge(x, on='IID')
        for a, b in itertools.combinations(sorted(fs), 2):
            rows.append([tool, st, te, a, b, len(S), round(S[a].corr(S[b]), 6)])
o = pd.DataFrame(rows, columns=['tool','set','test','t1','t2','n','r'])
o.to_csv(R + 'results/v2/mt_target_cor.tsv', sep='\t', index=False)
print(o.groupby('tool').r.describe().to_string())
print(o[o.set.str.contains('adcog')].groupby(['tool','t1','t2']).r.agg(['min','max','count']).to_string())
