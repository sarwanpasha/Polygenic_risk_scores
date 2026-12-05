#!/bin/bash
# LD reference on HM3-common variants: eur = ADSP NHW random 5k; amr = U19 all WGS; eas = ADSP Asian participants (Set A, n=575). Array 1-22.
#SBATCH -p ondemand
#SBATCH --constraint=cpu8mem64b
#SBATCH -c 8
#SBATCH -t 6:00:00
set -euo pipefail
anc=$1; chr=$SLURM_ARRAY_TASK_ID
R=/path/to/project; P2=plink2
mkdir -p $R/ldref/$anc
if [ "$anc" == "eas" ]; then PF=$R/geno/adsp/chr$chr; KP="--keep $R/data/final/ldref_adsp_asian.keep"; elif [ "$anc" == "eur" ]; then PF=$R/geno/adsp/chr$chr; KP="--keep $R/data/final/ldref_adsp_nhw5k.keep"; else PF=$R/geno/u19/chr$chr; KP=""; fi
$P2 --pfile $PF $KP --extract $R/ref/hm3_common.ids --make-bed --threads 8 --out $R/ldref/$anc/chr$chr
export PATH=/path/to/R-4.5.2/bin:$PATH
Rscript $R/scripts/32_corr.R $anc $chr
