#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; O=out/mrmash
Rscript 10_mrmash.R $D
for T in AD MEM; do python3 score_prs.py --bfile $D/geno --weights $O/$T.weights.tsv --ids $D/test.ids --out $O/$T.scores.tsv; done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
