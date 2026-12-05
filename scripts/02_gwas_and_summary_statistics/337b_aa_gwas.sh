#!/bin/bash
# 337b: ADSP African American (NHB) 70% training GWAS, Age + Sex + 10 PCs, same settings as 249b (array 1-22). Output gwas/anc_agesex/adspNHB_*_s70_chr*.
#SBATCH -J aa_gwas -p ondemand --constraint cpu8mem64b|cpu8mem64a|cpu4mem32a -c 4 -t 10:00:00 --array 1-22
#SBATCH -o /path/to/project/logs/337/337b.%A_%a.out
set -euo pipefail
R=/path/to/project; P2=plink2; c=$SLURM_ARRAY_TASK_ID
O=$R/gwas/anc_agesex; mkdir -p $O
for s in adspNHB_cog_s70 adspNHB_ad_s70; do
  extra=""; [[ $s == *_ad_* ]] && extra="firth-fallback"
  $P2 --pfile $R/geno/adsp/chr$c --keep $R/data/anc/$s.keep --pheno $R/data/anc/$s.pheno --covar $R/data/anc/$s.agesex.covar \
    --covar-name Age,Female,PC1-PC10 --covar-variance-standardize --maf 0.01 --glm hide-covar $extra --threads 4 --memory 28000 --out $O/${s}_chr$c
done
echo DONE chr$c
