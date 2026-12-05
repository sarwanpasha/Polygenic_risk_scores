#!/bin/bash
# 7-cohort chapter, stage B (after all GWAS and the AFR LD references): HM3 summary statistics (157), then all fits in parallel:
# PRS-CS (sst x chr), LDpred2, lassosum2, SBayesRC, MegaPRS (one task per sst), C+T + PRSice-2 (one task per sst x test pair);
# multi-trait: LDSC h2/rg -> mtPGS; MTAG -> PRS-CS; mr.mash-rss. c7 copies of 113-117 (paths prs/c7/; AFR panels added).
set -euo pipefail
R=/path/to/project; cd $R; L=$R/logs; B="sbatch --parsable -p ondemand"; RL='export PATH=/path/to/R-4.5.2/bin:$PATH;'
C16="--constraint cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a -c 16"; CQ='--constraint "cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a" -c 16'; C8="--constraint cpu8mem64b -c 8"; C2="--constraint cpu8mem64b -c 2"; T=prs/c7/tasks
LINE='set -- $(sed -n "${SLURM_ARRAY_TASK_ID}p" '
sed 's#prs/anc/#prs/c7/#g' scripts/113_ldpred2.R > scripts/c7_ldpred2.R; sed 's#prs/anc/#prs/c7/#g' scripts/114_lassosum2.R > scripts/c7_lassosum2.R
sed 's#prs/anc/#prs/c7/#g' scripts/116_megaprs.py > scripts/c7_megaprs.py; sed 's#prs/anc/#prs/c7/#g; s#results/anc/#results/c7/#g' scripts/117_ldsc.R > scripts/c7_ldsc.R
python3 - <<'P'
s = open('scripts/115_sbayesrc.py').read().replace('prs/anc/', 'prs/c7/')
s = s.replace("'amr':S+'ldm_amr'}", "'amr':S+'ldm_amr','afr':S+'ldm_afr'}")
s = s.replace('{"annot_amr.txt" if anc=="amr" else "annot_baseline2.2.txt"}', '{"annot_"+anc+".txt" if anc in ("amr","afr") else "annot_baseline2.2.txt"}')
open('scripts/c7_sbayesrc.py', 'w').write(s)
P
mkdir -p prs/c7 results/c7
s=$($B ${1:+-d afterany:$1} $C16 -t 06:00:00 -J c7_sst -o $L/157_c7_sst.%j.out --wrap "python3 scripts/157_c7_sst.py && python3 scripts/160_c7_lists.py fit")
cat > prs/c7/stageB_submit.sh <<EOS
set -e; cd $R
n=\$(wc -l < $T/prscs.txt); cs=\$(sbatch --parsable -p ondemand $C2 -t 12:00:00 --array 1-\$n%400 -J c7_prscs -o $L/162_c7_prscs.%A_%a.out scripts/162_c7_prscs.sh $T/prscs.txt)
n=\$(wc -l < $T/fit.txt)
ld=\$(sbatch --parsable -p ondemand $CQ -t 12:00:00 --array 1-\$n -J c7_ldpred2 -o $L/c7_ldpred2.%A_%a.out --wrap '$RL $LINE $T/fit.txt); Rscript scripts/c7_ldpred2.R \$1 \$2')
la=\$(sbatch --parsable -p ondemand $CQ -t 12:00:00 --array 1-\$n -J c7_lasso -o $L/c7_lasso.%A_%a.out --wrap '$RL $LINE $T/fit.txt); Rscript scripts/c7_lassosum2.R \$1 \$2')
sb=\$(sbatch --parsable -p ondemand $CQ -t 24:00:00 --array 1-\$n -J c7_sbrc -o $L/c7_sbrc.%A_%a.out --wrap '$LINE $T/fit.txt); python3 scripts/c7_sbayesrc.py \$1 \$2')
mg=\$(sbatch --parsable -p ondemand $CQ -t 12:00:00 --array 1-\$n -J c7_mega -o $L/c7_mega.%A_%a.out --wrap '$LINE $T/fit.txt); python3 scripts/c7_megaprs.py fit \$1 \$2')
n=\$(wc -l < $T/pairs.txt); ct=\$(sbatch --parsable -p ondemand $CQ -t 08:00:00 --array 1-\$n%120 -J c7_ct -o $L/169_c7_ct.%A_%a.out --wrap '$LINE $T/pairs.txt); python3 scripts/169_c7_ct.py \$1 \$2')
LC=""; MG=""; MR=""; MP=""
for st in \$(cat $T/mt.txt); do
 anc=\$(awk -v s=\$st '\$1==s{print \$2}' prs/c7/mt_sets.tsv); ss=\$(awk -v s=\$st '\$1==s{print \$5}' prs/c7/mt_sets.tsv | tr ',' ' ')
 lc=\$(sbatch --parsable -p ondemand -d afterany:\$ld $C8 -t 04:00:00 -J c7_ldsc_\$st -o $L/c7_ldsc_\$st.%j.out --wrap "$RL Rscript scripts/c7_ldsc.R \$anc \$st \$ss"); LC="\$LC:\$lc"
 m0=\$(sbatch --parsable -p ondemand -d afterok:\$lc $C8 -t 02:00:00 -J c7_mtpgs_prep_\$st -o $L/c7_mtpgs_prep_\$st.%j.out --wrap "python3 scripts/172_c7_mtpgs.py prep \$st")
 k=\$(awk -v s=\$st '\$1==s{print \$4}' prs/c7/mt_sets.tsv | tr ',' '\n' | wc -l); n=\$((k*22))
 m1=\$(sbatch --parsable -p ondemand -d afterok:\$m0 --constraint cpu8mem64b -c 4 -t 08:00:00 --array 1-\$n -J c7_mtpgs_\$st -o $L/c7_mtpgs_\$st.%A_%a.out --wrap "i=\\\$((SLURM_ARRAY_TASK_ID-1)); python3 scripts/172_c7_mtpgs.py run \$st \\\$((i/22)) \\\$((i%22+1))")
 m2=\$(sbatch --parsable -p ondemand -d afterany:\$m1 $C2 -t 01:00:00 -J c7_mtpgs_col_\$st -o $L/c7_mtpgs_col_\$st.%j.out --wrap "python3 scripts/172_c7_mtpgs.py collect \$st"); MP="\$MP:\$m2"
 mt=\$(sbatch --parsable -p ondemand $CQ -t 06:00:00 -J c7_mtag_\$st -o $L/c7_mtag_\$st.%j.out --wrap "python3 scripts/171_c7_mtag.py \$st")
 mc=\$(sbatch --parsable -p ondemand -d afterok:\$mt $C2 -t 01:00:00 -J c7_mtag_cs_\$st -o $L/c7_mtag_cs_\$st.%j.out --wrap "n=\\\$(wc -l < prs/c7/mtag/prscs_tasks_\$st.txt); sbatch --parsable -p ondemand $C2 -t 12:00:00 --array 1-\\\$n -J c7_prscs_mtag_\$st -o $L/c7_prscs_mtag.%A_%a.out scripts/162_c7_prscs.sh prs/c7/mtag/prscs_tasks_\$st.txt > prs/c7/mtag/jobid_\$st.txt"); MG="\$MG:\$mc"
 r0=\$(sbatch --parsable -p ondemand $C8 -t 02:00:00 -J c7_mrmash_prior_\$st -o $L/c7_mrmash_prior_\$st.%j.out --wrap "$RL Rscript scripts/173_c7_mrmash.R prior \$st")
 r1=\$(sbatch --parsable -p ondemand -d afterok:\$r0 $C8 -t 10:00:00 --array 1-22 -J c7_mrmash_\$st -o $L/c7_mrmash_\$st.%A_%a.out --wrap "$RL Rscript scripts/173_c7_mrmash.R run \$st \\\$SLURM_ARRAY_TASK_ID")
 r2=\$(sbatch --parsable -p ondemand -d afterany:\$r1 $C2 -t 01:00:00 -J c7_mrmash_col_\$st -o $L/c7_mrmash_col_\$st.%j.out --wrap "$RL Rscript scripts/173_c7_mrmash.R collect \$st"); MR="\$MR:\$r2"
done
echo "prscs \$cs ldpred2 \$ld lassosum2 \$la sbayesrc \$sb megaprs \$mg ct \$ct ldsc\$LC mtpgs\$MP mtag\$MG mrmash\$MR" | tee prs/c7/stageB_jobs.txt
EOS
b=$($B -d afterok:$s $C2 -t 01:00:00 -J c7_stageB_submit -o $L/163_c7_stageB_submit.%j.out --wrap "bash prs/c7/stageB_submit.sh")
echo "$(date '+%F %T') 163_c7_stageB.sh: sst $s submit $b (job ids in prs/c7/stageB_jobs.txt)" | tee -a results/JOBS.txt
