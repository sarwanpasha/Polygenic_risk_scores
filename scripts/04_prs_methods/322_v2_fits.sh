#!/bin/bash
# 322 (2026-11-21, tool audit fixes 1-2): refits for the 38 AD / cognition GWAS in prs/c7/tasks/fit_v2.txt (NAME ANC):
#   LDpred2-grid with APOE kept (c7_ldpred2g.R), lassosum2 with APOE kept (c7_lassosum2a.R), MegaPRS with APOE kept (c7_megaprsa.py).
# One array task per GWAS and tool, 16 cores each. Original fits (prs/c7/ldpred2_w, lassosum2_w, megaprs_w) are untouched.
set -euo pipefail
R=/path/to/project; cd $R; T=prs/c7/tasks/fit_v2.txt; n=$(wc -l < $T); L=logs/322; mkdir -p $L
RL='export PATH=/path/to/R-4.5.2/bin:$PATH;'
CQ='--constraint=cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a'
LINE='set -- $(sed -n "$SLURM_ARRAY_TASK_ID"p '$T');'
a=$(sbatch --parsable -p ondemand "$CQ" -c 16 -t 24:00:00 --array 1-$n -J v2_ldpred2g -o $L/ldpred2g.%A_%a.out --wrap "$RL $LINE Rscript scripts/c7_ldpred2g.R \$1 \$2")
b=$(sbatch --parsable -p ondemand "$CQ" -c 16 -t 12:00:00 --array 1-$n -J v2_lasso2a -o $L/lassosum2a.%A_%a.out --wrap "$RL $LINE Rscript scripts/c7_lassosum2a.R \$1 \$2")
c=$(sbatch --parsable -p ondemand "$CQ" -c 16 -t 12:00:00 --array 1-$n -J v2_megaprsa -o $L/megaprsa.%A_%a.out --wrap "$LINE python3 scripts/c7_megaprsa.py fit \$1 \$2")
echo "ldpred2g $a lassosum2a $b megaprsa $c"
