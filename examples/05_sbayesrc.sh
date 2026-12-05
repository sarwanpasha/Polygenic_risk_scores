#!/bin/bash
# SBayesRC (Zheng et al. 2024) in GCTB: functional-annotation prior. With real data use the published eigen-decomposed LD matrices
# (e.g., UK Biobank HapMap3) and the BaselineLD v2.2 annotations; here the LD matrices are built from the simulated reference panel
# and the annotation file has an intercept and one random binary annotation. GCTB = path to the gctb binary (https://cnsgenomics.com/software/gctb/).
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; GCTB=${GCTB:-gctb}; O=out/sbayesrc; mkdir -p $O
awk 'NR==1{print "Block\tChrom\tStartBP\tEndBP"; next}{print NR-1"\t"$1"\t"$2"\t"$3-1}' $D/blocks.txt > $O/blocks.info
[ -d $O/ldm ] || { $GCTB --bfile $D/ref --make-block-ldm --block-info $O/blocks.info --out $O/ldm --thread 2 > $O/ldm.log
                   $GCTB --ldm $O/ldm --make-ldm-eigen --out $O/ldm --thread 2 >> $O/ldm.log; }
python3 -c "
import pandas as pd, numpy as np; b = pd.read_csv('$D/ref.bim', sep=r'\s+', header=None)
rng = np.random.default_rng(1); pd.DataFrame({'SNP': b[1], 'Intercept': 1, 'Annot1': rng.integers(0, 2, len(b))}).to_csv('$O/annot.txt', sep='\t', index=False)"
for T in AD MEM; do
  $GCTB --ldm-eigen $O/ldm --gwas-summary $D/fmt/$T.ma --impute-summary --thread 2 --out $O/$T > $O/$T.impute.log
  $GCTB --ldm-eigen $O/ldm --gwas-summary $O/$T.imputed.ma --annot $O/annot.txt --sbayes RC \
    --thread 2 --seed 1 --out $O/${T}_sbrc > $O/$T.sbrc.log
  awk 'NR==1{print "SNP\tA1\tSBayesRC"; next}{print $2"\t"$5"\t"$8}' $O/${T}_sbrc.snpRes > $O/$T.weights.tsv
  python3 score_prs.py --bfile $D/geno --weights $O/$T.weights.tsv --ids $D/test.ids --out $O/$T.scores.tsv
done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
