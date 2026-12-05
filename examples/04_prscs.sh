#!/bin/bash
# PRS-CS-auto (Ge et al. 2019): continuous shrinkage prior, global shrinkage learned from the data (phi = auto).
# With real data use the 1000 Genomes or UK Biobank LD panel of the matching ancestry from the PRS-CS website; here the panel is
# built from the simulated reference (make_ld_refs.py). PRSCS = path to PRScs.py (https://github.com/getian107/PRScs).
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; PRSCS=${PRSCS:-PRScs/PRScs.py}; O=out/prscs; mkdir -p $O
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
for T in ${TRAITS:-AD MEM}; do
  N=$(awk -F'\t' 'NR==2{print $8}' $D/fmt/$T.ma)
  for C in $(cut -f1 $D/geno.bim | sort -un); do
    python3 $PRSCS --ref_dir=$D/ldblk_1kg_dummy --bim_prefix=$D/geno --sst_file=$D/fmt/$T.prscs --n_gwas=$N --chrom=$C \
      --n_iter=400 --n_burnin=200 --seed=1 --out_dir=$O/$T > $O/${T}_chr$C.log
  done
  cat $O/${T}_pst_eff_a1_b0.5_phiauto_chr*.txt | awk 'BEGIN{print "SNP\tA1\tPRSCS"}{print $2"\t"$4"\t"$6}' > $O/$T.weights.tsv
  python3 score_prs.py --bfile $D/geno --weights $O/$T.weights.tsv --ids $D/test.ids --out $O/$T.scores.tsv
done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
