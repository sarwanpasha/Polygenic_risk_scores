#!/bin/bash
# Clumping and thresholding with PRSice-2 (Choi & O'Reilly 2019): clumping r2 0.1 within 250 kb, using the test genotypes as LD
# reference, and the 250-threshold grid of the pipeline; the threshold is chosen later inside each cross-validation training fold.
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; PRSICE=${PRSICE:-PRSice_linux}; O=out/prsice2; mkdir -p $O
TH=$(python3 -c "import numpy as np; print(','.join(str(float(t)) for t in sorted(set([float(f'{x:.3g}') for x in np.logspace(np.log10(5e-8), -3, 50)] + [round(x, 3) for x in np.arange(0.001, 1.0, 0.005)] + [1.0]))))")
for T in AD MEM EXF LAN; do
  $PRSICE --base $D/fmt/$T.prsice --snp SNP --chr CHR --bp BP --A1 A1 --A2 A2 --stat BETA --beta --pvalue P \
    --target $D/geno --keep $D/test.keep --clump-kb 250 --clump-r2 0.1 --clump-p 1 --bar-levels $TH \
    --fastscore --no-full --no-regress --all-score --score sum --thread 2 --out $O/$T > $O/$T.stdout
  awk 'NR==1{$1=""; sub(/^ /,""); gsub(/ /,"\t"); print; next}{$1=""; sub(/^ /,""); gsub(/ /,"\t"); print}' $O/$T.all_score > $O/$T.scores.tsv
done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
