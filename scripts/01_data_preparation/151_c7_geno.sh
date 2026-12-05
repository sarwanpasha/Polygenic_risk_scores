#!/bin/bash
# 7-cohort chapter: HM3 genotypes of FHS, WHI, MESA, GAPP, HCHS/SOL (one array task per cohort x chromosome)
#SBATCH -J c7_geno -p ondemand --constraint cpu8mem64b -c 8 -t 16:00:00
#SBATCH -o /path/to/project/logs/151_c7_geno.%A_%a.out
set -euo pipefail
R=/path/to/project; G=/path/to/lab
L=(fhs whi mesa gapp hchs); i=$((SLURM_ARRAY_TASK_ID-1)); co=${L[$((i/22))]}; c=$((i%22+1))
case $co in
 fhs) F="$(ls $G/NotBackedUp/New_QC_user/Framingham/collaborator/Merged/all_chr_merged_FHS.*)";;
 whi) F="$(ls $G/WHI/analysis/imputed_plink/*/chr$c.p*)";;
 mesa) F="$G/GT_ADMIX/MESA/TOPMED_oct_2024/chr_$c.zip $G/GT_ADMIX/MESA/TOPMED_oct_2024/PASSWORD.txt";;
 gapp) F="$(ls $G/NotBackedUp/New_QC_user/GAPP/all_chr_merged.*)";;
 hchs) F="$(ls $G/GT_ADMIX/scripts/dbGAP_SRAtoolkit/HSOL/phg000663.v2.HCHS_SOL_Hisp.genotype-calls-matrixfmt.c2/subject_level_PLINK/SOL_TOP_subject_level_filtered_c2.*)";;
esac
lfs hsm_restore $F 2>/dev/null || true
for k in $(seq 1 240); do n=$(lfs hsm_state $F 2>/dev/null | grep -c released || true); [ "$n" -eq 0 ] && break; sleep 30; done
python3 $R/scripts/151_c7_geno.py $co $c
