#!/bin/bash
# ADSP Whites (NHW) training GWAS re-run with Age + Sex + 10 PCs (array 1-22, one chromosome per task). Same tools / filters as the
# originals (95c_anc_gwas.sh for cognition + AD, 227_np_lf_gwas.sh braak for the Braak sets); only the covariates change
# (239_adspNHW_agesex_covar.py -> <set>.agesex.covar). Outputs: gwas/anc_agesex/ and c7/gwas_agesex/ (originals kept untouched).
# Usage: sbatch --array 1-22 240_adspNHW_agesex_gwas.sh anc|braak
#SBATCH -J nhw_agesex_gwas -p ondemand --constraint cpu8mem64b -c 8 -t 10:00:00
#SBATCH -o /path/to/project/logs/agesex/240_gwas.%A_%a.out
set -euo pipefail
R=/path/to/project; P2=plink2; c=$SLURM_ARRAY_TASK_ID
O=$R/gwas/anc_agesex; OB=$R/c7/gwas_agesex; mkdir -p $O $OB
CN="--covar-name Age,Female,PC1-PC10 --covar-variance-standardize --threads 8 --memory 56000"
case $1 in
anc) for s in adspNHW_cog_disj adspNHW_ad_disj; do
       extra=""; [[ $s == *_ad_* ]] && extra="firth-fallback"
       $P2 --pfile $R/geno/adsp/chr$c --keep $R/data/anc/$s.keep --pheno $R/data/anc/$s.pheno --covar $R/data/anc/$s.agesex.covar $CN \
         --maf 0.01 --glm hide-covar $extra --out $O/${s}_chr$c
     done ;;
braak) for s in npadspA npadsp; do
       $P2 --pfile $R/geno/adsp/chr$c --extract $R/ref/hm3_common.ids --keep $R/c7/train/$s.keep --pheno $R/c7/train/$s.pheno --pheno-name BRAAK,B56 \
         --covar $R/c7/train/$s.agesex.covar $CN --maf 0.01 --glm hide-covar firth-fallback --out $OB/${s}_chr$c
     done ;;
*) echo "usage: anc|braak"; exit 1 ;;
esac
echo DONE $1 chr$c
