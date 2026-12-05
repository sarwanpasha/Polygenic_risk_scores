#!/bin/bash
# Downloads the Pan-UKB flat summary-statistic files listed in ext/panukb/files.tsv (224_panukb_list.py) into ext/panukb/raw/ and checks
# each md5 against the Pan-UKB manifest. One array task per file. Submit: sbatch --array 1-7 scripts/224_dl_panukb.sh
#SBATCH -J pukb_dl -p ondemand --constraint cpu8mem64b -c 1 -t 06:00:00
#SBATCH -o /path/to/project/logs/panukb/dl.%A_%a.out
set -euo pipefail
R=/path/to/project; D=$R/ext/panukb/raw; mkdir -p $D
L=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} NR-1=='$SLURM_ARRAY_TASK_ID'{print $h["code"], $h["url"], $h["md5"]}' $R/ext/panukb/files.tsv)
read code url md5 <<< "$L"; f=$D/$(basename $url)
[ -s $f ] || curl -sSfL --retry 5 -o $f.part "$url" && mv -f $f.part $f 2>/dev/null || true
got=$(md5sum $f | cut -d' ' -f1)
echo "$code $(basename $f) md5 $got expected $md5 $([ "$got" = "$md5" ] && echo OK || echo MISMATCH)"
