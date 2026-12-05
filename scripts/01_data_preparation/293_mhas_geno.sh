#!/bin/bash
# 293: MHAS TOPMed-imputed genotypes (GT_ADMIX/MHAS_imputation/JAN2022/TOPMed_imputation_sept2022/vcf_files, read only) -> HM3 PLINK
# test genotypes c7/geno/mhas/hm3_chr{1..22} and merged c7/hm3geno/mhas_all (dosage DS hard-called by plink2; imputation R2 >= 0.8;
# MAF >= 0.01; variant ID chr:pos:ref:alt as in ref/hm3_common.ids). Array 1-22, then 'merge'.
# Usage: sbatch --array 1-22 293_mhas_geno.sh ; sbatch 293_mhas_geno.sh merge
#SBATCH -J mhas_geno -p ondemand --constraint cpu8mem64b -c 8 -t 08:00:00
#SBATCH -o /path/to/project/logs/fa/mhas_geno.%A_%a.out
set -euo pipefail
R=/path/to/project; P2=plink2; P1=plink
V=/path/to/lab/GT_ADMIX/MHAS_imputation/JAN2022/TOPMed_imputation_sept2022/vcf_files; O=$R/c7/geno/mhas; mkdir -p $O $R/c7/hm3geno
if [ "${1:-}" == "merge" ]; then
  ls $O/hm3_chr*.bed | sed 's/.bed$//' | sort -V > $O/merge.txt
  $P1 --merge-list $O/merge.txt --make-bed --allow-no-sex --out $R/c7/hm3geno/mhas_all
  echo DONE merge; exit 0
fi
c=$SLURM_ARRAY_TASK_ID
$P2 --vcf $V/chr${c}.dose.vcf.gz dosage=DS --extract-if-info "R2>=0.8" --maf 0.01 --output-chr 26 --max-alleles 2 --threads 8 --memory 50000 --make-bed --out $O/tmp_chr$c
awk 'BEGIN{OFS="\t"}{$2=$1":"$4":"$6":"$5; print}' $O/tmp_chr$c.bim > $O/tmp_chr$c.bim2 && mv $O/tmp_chr$c.bim2 $O/tmp_chr$c.bim
$P2 --bfile $O/tmp_chr$c --extract $R/ref/hm3_common.ids --rm-dup exclude-all --make-bed --threads 8 --out $O/hm3_chr$c
rm -f $O/tmp_chr$c.*
echo DONE chr$c
