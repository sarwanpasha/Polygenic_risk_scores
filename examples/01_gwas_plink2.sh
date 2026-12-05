#!/bin/bash
# GWAS as in the pipeline (PLINK 2.0; Chang et al. 2015): logistic regression for AD with Firth fallback, linear regression for the
# cognitive scores, adjusting for age, sex and principal components, minor allele frequency >= 0.01, training participants only.
# (simulate_data.py already writes equivalent summary statistics; this script shows the PLINK 2 commands used on real data.)
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; PLINK2=${PLINK2:-plink2}; O=out/gwas; mkdir -p $O
awk 'NR==1{print "#FID\tIID\t"$2"\t"$3"\t"$4"\t"$5; next}{print $1"\t"$1"\t"$2+1"\t"$3"\t"$4"\t"$5}' $D/pheno.tsv > $O/pheno.txt   # AD coded 1/2
awk 'NR==1{print "#FID\tIID\tAge\tSex\tPC1\tPC2\tPC3\tPC4"; next}{print $1"\t"$1"\t"$6"\t"$7"\t"$9"\t"$10"\t"$11"\t"$12}' $D/pheno.tsv > $O/covar.txt
$PLINK2 --bfile $D/geno --keep $D/train.keep --pheno $O/pheno.txt --pheno-name AD --covar $O/covar.txt --covar-variance-standardize \
  --glm firth-fallback hide-covar --maf 0.01 --out $O/AD
$PLINK2 --bfile $D/geno --keep $D/train.keep --pheno $O/pheno.txt --pheno-name MEM,EXF,LAN --covar $O/covar.txt --covar-variance-standardize \
  --glm hide-covar --maf 0.01 --out $O/cog
ls $O
