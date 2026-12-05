#!/bin/bash
# 337 chain (2026-12-04, request): ADSP African American 70/30 split -> GWAS -> HM3 sst -> fits (PRS-CS, LDpred2-grid, lassosum2, MegaPRS,
# SBayesRC; APOE kept, as v2) + PRSice-2 fine grid -> scoring -> 323 evaluation (PRS only) and 336 base/full for adspNHB AD. Submits only.
# Usage: 337_chain.sh <337a job id>
set -euo pipefail
R=/path/to/project; cd $R; L=logs/337; mkdir -p $L
RL='export PATH=/path/to/R-4.5.2/bin:$PATH;'
CQ='--constraint=cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a'; C8='--constraint=cpu8mem64b|cpu8mem64a|cpu4mem32a'
g=$(sbatch --parsable -d afterok:$1 scripts/337b_aa_gwas.sh)
s=$(sbatch --parsable -d afterok:$g -p ondemand "$C8" -c 4 -t 02:00:00 -J aa_sst -o $L/337c.%j.out --wrap "python3 scripts/337c_aa_sst.py")
LINE='set -- $(sed -n "$SLURM_ARRAY_TASK_ID"p prs/c7/tasks/fit_aa.txt);'
p=$(sbatch --parsable -d afterok:$s -p ondemand "$C8" -c 2 -t 12:00:00 --array 1-88 -J aa_prscs -o $L/prscs.%A_%a.out scripts/162_c7_prscs.sh prs/c7/tasks/prscs_aa.txt)
a=$(sbatch --parsable -d afterok:$s -p ondemand "$CQ" -c 16 -t 24:00:00 --array 1-4 -J aa_ldpred2g -o $L/ldpred2g.%A_%a.out --wrap "$RL $LINE Rscript scripts/c7_ldpred2g.R \$1 \$2")
b=$(sbatch --parsable -d afterok:$s -p ondemand "$CQ" -c 16 -t 12:00:00 --array 1-4 -J aa_lasso2a -o $L/lassosum2a.%A_%a.out --wrap "$RL $LINE Rscript scripts/c7_lassosum2a.R \$1 \$2")
c=$(sbatch --parsable -d afterok:$s -p ondemand "$CQ" -c 16 -t 12:00:00 --array 1-4 -J aa_megaprsa -o $L/megaprsa.%A_%a.out --wrap "$LINE python3 scripts/c7_megaprsa.py fit \$1 \$2")
d=$(sbatch --parsable -d afterok:$s -p ondemand "$CQ" -c 16 -t 24:00:00 --array 1-4 -J aa_sbrc -o $L/sbayesrc.%A_%a.out --wrap "$LINE python3 scripts/c7_sbayesrc.py \$1 \$2")
e=$(sbatch --parsable -d afterok:$s -p ondemand "$C8" -c 8 -t 06:00:00 --array 1-4 -J aa_prsice2 -o $L/prsice2.%A_%a.out --wrap 'set -- $(sed -n "$SLURM_ARRAY_TASK_ID"p prs/c7/tasks/fit_aa.txt); python3 scripts/325_prsice_v2.py $1 adspNHB')
S=""
for M in prscs ldpred2g lassosum2a megaprsa sbayesrc; do
  case $M in prscs) dep=$p;; ldpred2g) dep=$a;; lassosum2a) dep=$b;; megaprsa) dep=$c;; sbayesrc) dep=$d;; esac
  j=$(sbatch --parsable -d afterok:$dep -p ondemand "$C8" -c 4 -t 08:00:00 -J aa_score_$M -o $L/score_$M.%j.out --wrap "export ONLY=adspNHB; python3 scripts/167_c7_score.py $M")
  S="$S:$j"
done
v=$(sbatch --parsable -d afterok$S:$e -p ondemand "$C8" -c 4 -t 04:00:00 -J aa_auc -o $L/323_adspNHB.%j.out --wrap "python3 scripts/323_v2_auc.py adspNHB AD && python3 scripts/336_v2_base_full.py adspNHB AD")
echo "gwas $g sst $s prscs $p ldpred2g $a lassosum2a $b megaprsa $c sbayesrc $d prsice2 $e score$S eval $v"
echo "$(date '+%F %T') 337_chain.sh: gwas $g sst $s prscs $p ldpred2g $a lassosum2a $b megaprsa $c sbayesrc $d prsice2 $e score$S eval $v" >> results/JOBS.txt
