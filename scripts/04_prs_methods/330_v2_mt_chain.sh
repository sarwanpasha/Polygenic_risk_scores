#!/bin/bash
# 330 (2026-11-22, v2 multi-trait): mtPGS and mr.mash refit with the APOE region kept (172a/172ba, 173a/173ba) for the sets used in v2
# (ADSP Set A NHW and Hispanic, full ADSP NHW/NHB/Hispanic, and the AD + cognition sets), scoring (167 test cohorts, 300 MESA/MHAS/U19),
# wMT-SBLUP for MESA/MHAS/U19 (174mm), association (301_v2) for mtag, wmt, mtpgsa, mrmasha, and one final 323 run over all 24 tasks
# (single-trait + Braak + multi-trait) after every score exists. Replaces the NHW-only 323 rerun (job 541).
cd /path/to/project; L=logs/330; mkdir -p $L prs/c7/mtpgsa_w prs/c7/mrmasha_w
RL='export PATH=/path/to/R-4.5.2/bin:$PATH;'; C8='--constraint=cpu8mem64b|cpu8mem64a'; C2='--constraint=cpu8mem64b|cpu8mem64a|cpu4mem32a'
scancel 541 2>/dev/null
MP=''; MR=''
for st in adspNHW adspHispanic faNHW faNHB faHispanic faNHWadcog adspNHWadcog; do
  case $st in *adcog) PY=scripts/172ba_c7_mtpgs_adcog_apoe.py; RS=scripts/173ba_c7_mrmash_adcog_apoe.R;; *) PY=scripts/172a_c7_mtpgs_apoe.py; RS=scripts/173a_c7_mrmash_apoe.R;; esac
  k=$(awk -F'\t' -v s=$st '$1==s{print $4}' prs/c7/mt_sets.tsv | tr ',' '\n' | wc -l); n=$((k*22))
  m0=$(sbatch --parsable -p ondemand "$C8" -c 8 -t 02:00:00 -J v2mtpgs_prep_$st -o $L/mtpgs_prep_$st.out --wrap "python3 $PY prep $st")
  m1=$(sbatch --parsable -p ondemand -d afterok:$m0 "$C8" -c 4 -t 08:00:00 --array 1-$n -J v2mtpgs_$st -o $L/mtpgs_$st.%a.out --wrap 'i=$((SLURM_ARRAY_TASK_ID-1)); python3 '$PY' run '$st' $((i/22)) $((i%22+1))')
  m2=$(sbatch --parsable -p ondemand -d afterany:$m1 "$C2" -c 2 -t 01:00:00 -J v2mtpgs_col_$st -o $L/mtpgs_col_$st.out --wrap "python3 $PY collect $st"); MP=$MP:$m2
  r0=$(sbatch --parsable -p ondemand "$C8" -c 8 -t 02:00:00 -J v2mrmash_prior_$st -o $L/mrmash_prior_$st.out --wrap "$RL Rscript $RS prior $st")
  r1=$(sbatch --parsable -p ondemand -d afterok:$r0 "$C8" -c 8 -t 10:00:00 --array 1-22 -J v2mrmash_$st -o $L/mrmash_$st.%a.out --wrap "$RL Rscript $RS run $st \$SLURM_ARRAY_TASK_ID")
  r2=$(sbatch --parsable -p ondemand -d afterany:$r1 "$C2" -c 2 -t 01:00:00 -J v2mrmash_col_$st -o $L/mrmash_col_$st.out --wrap "$RL Rscript $RS collect $st"); MR=$MR:$r2
  echo $st mtpgs $m0 $m1 $m2 mrmash $r0 $r1 $r2
done
printf 'faNHW mesa_NHW\nfaNHB mesa_NHB\nfaHispanic mesa_Hispanic\nfaHispanic mhas\nfaHispanic u19\nfaHispanic u19_cu\n' > prs/c7/tasks/wmt_mm.txt
w=$(sbatch --parsable -p ondemand "$C2" -c 2 -t 02:00:00 --array 1-6 -J v2wmt_mm -o $L/wmt_mm.%a.out --wrap 'set -- $(sed -n "$SLURM_ARRAY_TASK_ID"p prs/c7/tasks/wmt_mm.txt); python3 scripts/174mm_wmt.py $1 $2')
a1=$(sbatch --parsable -p ondemand -d afterany:$w "$C2" -c 4 -t 06:00:00 -J v2mm_wmt -o logs/324/assoc_wmt.out --wrap "OUTSFX=_v2_wmt python3 scripts/301_mm_assoc_v2.py wmt")
a2=$(sbatch --parsable -p ondemand "$C2" -c 4 -t 06:00:00 -J v2mm_mtag -o logs/324/assoc_mtag.out --wrap "OUTSFX=_v2_mtag python3 scripts/301_mm_assoc_v2.py mtag")
SC=''
for M in mtpgsa mrmasha; do
  D=$MP; [ $M = mrmasha ] && D=$MR
  s=$(sbatch --parsable -p ondemand -d afterany$D --constraint="cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a" -c 16 -t 08:00:00 -J v2sc_$M -o $L/score_$M.out --wrap "python3 scripts/167_c7_score.py $M"); SC=$SC:$s
  k=$(sbatch --parsable -p ondemand -d afterany$D "$C2" -c 4 -t 06:00:00 -J v2mmsc_$M -o $L/mm_$M.out --wrap "python3 scripts/300_mm_score.py $M")
  a=$(sbatch --parsable -p ondemand -d afterany:$k "$C2" -c 4 -t 06:00:00 -J v2mm_$M -o logs/324/assoc_$M.out --wrap "OUTSFX=_v2_$M python3 scripts/301_mm_assoc_v2.py $M")
  echo $M score $s mm $k assoc $a
done
N=$(wc -l < prs/c7/tasks/auc_v2.txt)
e=$(sbatch --parsable -p ondemand -d afterany$SC:532:535:538:514 "$C2" -c 2 -t 04:00:00 --array 1-$N -J v2auc_all -o logs/324/aucall_%a.out --wrap 'set -- $(sed -n "$SLURM_ARRAY_TASK_ID"p prs/c7/tasks/auc_v2.txt); python3 scripts/323_v2_auc.py $1 $2')
echo wmt $w assoc_wmt $a1 assoc_mtag $a2 auc_all $e
