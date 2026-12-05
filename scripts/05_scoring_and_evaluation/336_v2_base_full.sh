#!/bin/bash
#SBATCH -J basefull -p ondemand --constraint cpu4mem32a -c 4 -t 04:00:00 --array=1-21
#SBATCH -o /path/to/project/logs/336/336_%a.%j.out
cd /path/to/project && L=$(sed -n "${SLURM_ARRAY_TASK_ID}p" scripts/336_v2_base_full.txt) && python3 scripts/336_v2_base_full.py $L
