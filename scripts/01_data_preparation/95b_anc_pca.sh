#!/bin/bash
# Ancestry-matched PRSice-2, step 2: 10 PCs within each training set (LD-pruned WGS variants), for use as GWAS covariates
#SBATCH -J anc_pca -p ondemand --constraint cpu8mem64b -c 8 -t 04:00:00
#SBATCH -o /path/to/project/logs/95b_anc_pca.%j.out
set -euo pipefail
R=/path/to/project; P2=plink2
for k in $R/data/anc/*.keep; do
  s=$(basename $k .keep)
  $P2 --pfile $R/geno/adsp/all_pruned --keep $k --maf 0.01 --pca 10 approx --threads 8 --memory 56000 --out $R/data/anc/$s.pca \
    || $P2 --pfile $R/geno/adsp/all_pruned --keep $k --maf 0.01 --pca 10 --threads 8 --memory 56000 --out $R/data/anc/$s.pca
  echo "PCA done $s"
done
