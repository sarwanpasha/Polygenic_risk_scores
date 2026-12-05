#!/bin/bash
# 324 (2026-11-21): v2 scoring (167 for test cohorts, 300 for MESA/MHAS/U19) for ldpred2g, lassosum2a, megaprsa, then 323 evaluation array.
cd /path/to/project; mkdir -p logs/324 prs/c7/tasks
C8='--constraint=cpu8mem64b|cpu8mem64a|cpu4mem32a'
python3 - <<'E'
import sys; sys.path.insert(0, 'scripts'); from c7cfg import TESTS
L = [f'{t} AD' for t in TESTS] + ['adspNHW braak56', 'adspNHB braak56', 'fhsNHW braak56', 'fhsNHW cerad23', 'adniNHW av45pos', 'adniNHW csfabpos', 'adniNHW csfptaupos']
open('prs/c7/tasks/auc_v2.txt', 'w').write('\n'.join(L) + '\n'); print(len(L), 'tasks')
E
D=''
for M in ldpred2g lassosum2a megaprsa; do
  j=$(sbatch --parsable -p ondemand "$C8" -c 4 -t 12:00:00 -J v2sc_$M -o logs/324/score_$M.out --wrap "python3 scripts/167_c7_score.py $M")
  k=$(sbatch --parsable -p ondemand "$C8" -c 4 -t 12:00:00 -J v2mm_$M -o logs/324/mm_$M.out --wrap "python3 scripts/300_mm_score.py $M")
  echo $M score $j mm $k; D=$D:$j
done
N=$(wc -l < prs/c7/tasks/auc_v2.txt)
a=$(sbatch --parsable -p ondemand "$C8" -c 2 -t 4:00:00 -J v2auc --array=1-$N -d afterok$D -o logs/324/auc_%a.out --wrap 'set -- $(sed -n "$SLURM_ARRAY_TASK_ID"p prs/c7/tasks/auc_v2.txt); python3 scripts/323_v2_auc.py $1 $2')
echo auc $a
