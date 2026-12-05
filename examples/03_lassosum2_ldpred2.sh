#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; O=out/bigsnpr
Rscript 03_lassosum2_ldpred2.R $D
for M in lassosum2 ldpred2grid; do for T in AD MEM; do
  python3 score_prs.py --bfile $D/geno --weights $O/${M}_$T.weights.tsv --ids $D/test.ids --out $O/${M}_$T.scores.tsv
done
python3 evaluate_prs.py --scores $O/${M}_AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/${M}_MEM.scores.tsv --compare-sign -1 --out $O/eval_${M}_AD_vs_MEM.tsv
done
