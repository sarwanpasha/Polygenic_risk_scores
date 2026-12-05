#!/bin/bash
# wMT-SBLUP (Maier et al. 2018, SMTpred): weighted combination of the single-trait PRS-CS scores of the four traits, with weights
# from SNP heritability, genetic correlation and GWAS sample size (here from ldsc_lite.py). Run 04_prscs.sh for all traits first
# (TRAITS="AD MEM EXF LAN" bash 04_prscs.sh). SMTPRED = path to smtpred.py (https://github.com/uqrmaie1/smtpred; Python 2.7: SMTPRED_PY).
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; SMTPRED=${SMTPRED:-smtpred/smtpred.py}; SMTPRED_PY=${SMTPRED_PY:-python2}; O=out/wmt; mkdir -p $O
for T in AD MEM EXF LAN; do [ -s out/prscs/$T.scores.tsv ] || { echo "missing out/prscs/$T.scores.tsv (run TRAITS='AD MEM EXF LAN' bash 04_prscs.sh)"; exit 1; }
  python3 -c "
import pandas as pd; p = pd.read_csv('out/prscs/$T.scores.tsv', sep='\t', dtype={'IID': str})
prof = pd.DataFrame({'FID': p.IID, 'IID': p.IID, 'PHENO': -9, 'CNT': 1, 'CNT2': 1, 'SCORE': p.iloc[:, 1]})
open('$O/$T.profile', 'w').write(' ' + prof.to_string(index=False) + '\n')"; done   # PLINK 1.9 .profile layout expected by SMTpred
read -r H2 RG NS < <(python3 -c "
import pandas as pd; L = pd.read_csv('$D/ldsc.tsv', sep='\t'); T = ['AD', 'MEM', 'EXF', 'LAN']
h = [max(float(L[(L.analysis == 'h2') & (L.trait1 == t)].estimate.iloc[0]), 0.01) for t in T]
n = [float(L[(L.analysis == 'h2') & (L.trait1 == t)].N.iloc[0]) for t in T]
r = [float(L[(L.analysis == 'rg') & (L.trait1 == T[i]) & (L.trait2 == T[j])].estimate.iloc[0]) for i in range(4) for j in range(i + 1, 4)]
print(','.join(map(str, h)), ','.join(map(str, r)), ','.join(map(str, n)))")
$SMTPRED_PY $SMTPRED --h2 ${H2//,/ } --rg ${RG//,/ } --n ${NS//,/ } --scorefiles $O/AD.profile $O/MEM.profile $O/EXF.profile $O/LAN.profile \
  --blup --alltraits --out $O/ > $O/smtpred.log
python3 -c "
import pandas as pd; s = pd.read_csv('$O/multi_trait.score', sep=r'\s+', dtype={'IID': str}); c = [x for x in s.columns if x not in ('FID', 'IID')]
for k, t in enumerate(['AD', 'MEM', 'EXF', 'LAN']):
    s[['IID', c[k]]].rename(columns={c[k]: 'wMT_SBLUP'}).to_csv('$O/' + t + '.scores.tsv', sep='\t', index=False)
print('wMT-SBLUP columns:', c)"
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
