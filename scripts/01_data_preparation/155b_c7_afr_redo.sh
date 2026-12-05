#!/bin/bash
# AFR LD references (redo): sample = ADSP NHB test-set people + NHB Set A people (max 5,000; 2-column keep for plink2), then
# bigsnpr LD (32_corr.R), SBayesRC eigen LD + annotation, MegaPRS correlations (same commands as 155_c7_nhb_afr.sh).
set -euo pipefail
R=/path/to/project; cd $R; L=$R/logs; B="sbatch --parsable -p ondemand"; P2=plink2; RL='export PATH=/path/to/R-4.5.2/bin:$PATH;'
(awk '{print $1"\t"$2}' data/groups/adsp_NHB_test.keep; awk '{print $1"\t"$1}' c7/ldref_keep/ldref_afr.keep) | sort -u | shuf --random-source=<(yes) | head -5000 > c7/ldref_keep/ldref_afr2.keep
wc -l c7/ldref_keep/ldref_afr2.keep
l=$($B --constraint cpu8mem64b -c 8 -t 08:00:00 --array 1-22 -J c7_ldref_afr -o $L/155_c7_ldref_afr.%A_%a.out --wrap \
 "mkdir -p ldref/afr; c=\$SLURM_ARRAY_TASK_ID; $P2 --pfile geno/adsp/chr\$c --keep c7/ldref_keep/ldref_afr2.keep --extract ref/hm3_common.ids --make-bed --threads 8 --out ldref/afr/chr\$c && $RL Rscript scripts/32_corr.R afr \$c")
echo L=$l
