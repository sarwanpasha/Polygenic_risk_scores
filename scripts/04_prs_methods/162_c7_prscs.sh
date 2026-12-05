#!/bin/bash
# 7-cohort chapter: PRS-CS-auto, one task per (summary statistics, chromosome); 1KG LD panel of the training ancestry
# (eur / afr / amr / eas). Usage: sbatch --array 1-N 162_c7_prscs.sh TASKFILE (lines: NAME CHR LD)
set -euo pipefail
R=/path/to/project; A=$R/prs/c7
read nm chr ld < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
export MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 OMP_NUM_THREADS=2
mkdir -p $A/prscs_out
[ -s $A/prscs_out/${nm}_pst_eff_a1_b0.5_phiauto_chr$chr.txt ] && { echo EXISTS; exit 0; }
python3 $R/tools/PRScs/PRScs.py --ref_dir=$R/ref/ldblk_1kg_$ld --bim_prefix=$R/ref/prscs_target \
 --sst_file=$A/prscs_in/$nm.txt --n_gwas=$(cat $A/prscs_in/$nm.n) --chrom=$chr --seed=1 --out_dir=$A/prscs_out/$nm
echo DONE $nm $chr
