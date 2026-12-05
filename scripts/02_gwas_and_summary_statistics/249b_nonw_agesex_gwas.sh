#!/bin/bash
# 249b: NON-White ADSP training GWAS re-run with Age + Sex + 10 PCs (array 1-22). Same tools / filters as 95c_anc_gwas.sh; only covariates change
# (249a -> <set>.agesex.covar). Output gwas/anc_agesex/ (originals in gwas/anc kept). Sets: all data/anc sets except adspNHW_*.
#SBATCH -J nonw_agesex_gwas -p ondemand --constraint cpu8mem64b -c 8 -t 10:00:00
#SBATCH -o /path/to/project/logs/agesex/249b_gwas.%A_%a.out
set -euo pipefail
R=/path/to/project; P2=plink2; c=$SLURM_ARRAY_TASK_ID
O=$R/gwas/anc_agesex; mkdir -p $O
for s in adspHispanic_cog_disj adspHispanic_ad_disj adspAsian_cog_disj adspAsian_ad_disj adspHispanic_cog_full adspHispanic_ad_full; do
  extra=""; [[ $s == *_ad_* ]] && extra="firth-fallback"
  $P2 --pfile $R/geno/adsp/chr$c --keep $R/data/anc/$s.keep --pheno $R/data/anc/$s.pheno --covar $R/data/anc/$s.agesex.covar \
    --covar-name Age,Female,PC1-PC10 --covar-variance-standardize --maf 0.01 --glm hide-covar $extra --threads 8 --memory 56000 --out $O/${s}_chr$c
done
echo DONE chr$c
