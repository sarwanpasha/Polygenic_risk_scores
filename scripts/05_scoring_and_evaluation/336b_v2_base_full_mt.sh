#!/bin/bash
#SBATCH -J basefullmt -p ondemand --constraint cpu4mem32a -c 4 -t 04:00:00 --array=1-4
#SBATCH -o /path/to/project/logs/336/336b_%a.%j.out
cd /path/to/project && L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" scripts/336b_v2_base_full_mt.txt) && python3 scripts/336b_v2_base_full_mt.py $L
