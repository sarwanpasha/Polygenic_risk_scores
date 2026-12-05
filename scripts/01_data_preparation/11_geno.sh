#!/bin/bash
# Usage (array 1-22): 11_geno.sh adsp|u19
#SBATCH --partition=ondemand
#SBATCH --constraint=cpu8mem64b
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
set -euo pipefail
C=$1; chr=$SLURM_ARRAY_TASK_ID
R=/path/to/project
P2=plink2
O=$R/geno/$C; mkdir -p $O
COMMON="--snps-only just-acgt --max-alleles 2 --maf 0.01 --geno 0.05 --output-chr 26 --set-all-var-ids @:#:\$1:\$2 --new-id-max-allele-len 50 --rm-dup exclude-all --threads 8 --memory 56000"
if [ "$C" == "adsp" ]; then
  $P2 --bfile /path/to/data/ADSP_R5/plink/All_ADSP_R5/merged_common_all_chr \
      --chr $chr --keep $R/data/final/adsp_keep_all.txt $COMMON --make-pgen --out $O/chr$chr
else
  V=/path/to/data/READD_ADSP/wgs/Updated/READD-HI-2361-wgs.chr$chr.snp.indel.recalibrated.ID_update_final.vcf.gz
  $P2 --vcf $V --double-id --vcf-half-call m --var-filter $COMMON --make-pgen --out $O/chr$chr
fi
# LD-pruned set for PCA (common, outside long-range LD handled by MAF/prune only)
$P2 --pfile $O/chr$chr --maf 0.05 --indep-pairwise 500kb 1 0.1 --threads 8 --out $O/chr${chr}_prune
$P2 --pfile $O/chr$chr --extract $O/chr${chr}_prune.prune.in --make-pgen --threads 8 --out $O/chr${chr}_pruned
echo DONE chr$chr
