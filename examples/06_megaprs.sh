#!/bin/bash
# MegaPRS (Zhang, Prive, Vilhjalmsson & Speed 2021) in LDAK: LD correlations from the reference panel within LD blocks, then
# --mega-prs with LDAK's default heritability model; the hyper-parameters are chosen by LDAK's pseudo cross-validation of the
# summary statistics. LDAK = path to the LDAK binary (https://dougspeed.com/ldak/).
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; LDAK=${LDAK:-ldak}; O=out/megaprs; mkdir -p $O
awk 'NR==1{print "Chromosome Basepair"; next}{print $1" "$2}' $D/blocks.txt > $O/breaks.txt
[ -s $O/cors.cors.bin ] || $LDAK --calc-cors $O/cors --bfile $D/ref --break-points $O/breaks.txt --max-threads 2 > $O/cors.log
for T in AD MEM; do
  $LDAK --mega-prs $O/$T --summary $D/fmt/$T.ldak --cors $O/cors --allow-ambiguous YES --max-threads 2 > $O/$T.log
  awk 'NR==1{print "SNP\tA1\tMegaPRS"; next}{print $1"\t"$2"\t"$5}' $O/$T.effects > $O/$T.weights.tsv
  python3 score_prs.py --bfile $D/geno --weights $O/$T.weights.tsv --ids $D/test.ids --out $O/$T.scores.tsv
done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
