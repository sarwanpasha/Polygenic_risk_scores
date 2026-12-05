#!/bin/bash
# 7-cohort chapter: WHI APOE (rs429358, rs7412) dosages per sub-study from the TOPMed-imputed pgen (no R2 filter; R2 saved in apoe_info_<s>.txt),
# then the WHI training/test sets (153 whi) and the WHI GWAS array (156 with c7/gwas_tasks_whi.txt). Read-only on sources; writes c7/ only.
#SBATCH -J c7_whi_fix -p ondemand --constraint "cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a" -c 16 -t 08:00:00
#SBATCH -o /path/to/project/logs/152_c7_whi_apoe.%j.out
set -euo pipefail
R=/path/to/project; C=$R/c7; cd $R; P2=plink2; W=/path/to/lab/WHI/analysis/imputed_plink
for s in share whims garnet lls; do
  $P2 --pfile $W/$s/chr19 --chr 19 --from-bp 44908600 --to-bp 44908900 --output-chr 26 --set-all-var-ids @:#:\$r:\$a --new-id-max-allele-len 1000 \
      --make-pgen --threads 8 --out $C/geno/whi/tmp/apoe_$s
  $P2 --pfile $C/geno/whi/tmp/apoe_$s --export A --threads 8 --out $C/geno/whi/apoe_$s
  grep -E "44908684|44908822" $C/geno/whi/tmp/apoe_$s.pvar > $C/geno/whi/apoe_info_$s.txt || true
  head -1 $C/geno/whi/apoe_$s.raw | tr '\t' ' ' | cut -c1-300
done
python3 scripts/153_c7_pheno.py whi
: > $C/gwas_tasks_whi.txt
for g in NHW NHB Hispanic Asian; do
  if [ -f $C/train/whi_${g}_setA.keep ]; then for c in $(seq 1 22); do echo "whi_${g}_setA whi $c" >> $C/gwas_tasks_whi.txt; done; fi
done
n=$(wc -l < $C/gwas_tasks_whi.txt)
if [ "$n" -gt 0 ]; then j=$(sbatch --parsable --array 1-$n scripts/156_c7_gwas.sh $C/gwas_tasks_whi.txt); echo "WHI GWAS array $j ($n tasks)"; echo "$(date '+%F %T') 152_c7_whi_apoe.sh: WHI GWAS array $j ($n tasks)" >> results/JOBS.txt; echo $j > $C/gwas_jobid_whi.txt; fi
echo DONE
