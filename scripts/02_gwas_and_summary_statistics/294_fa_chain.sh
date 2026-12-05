#!/bin/bash
# 294: full-ADSP (Set A + Set B) training GWAS for NHW, NHB, Hispanic, Asian. Every step is an sbatch job.
# 0 KING ADSP vs MHAS (after MHAS HM3 genotypes, job 151033)  1 290_fa_sets.py final (after all KING jobs; drops ADSP people related to any test cohort)
# 2 PCA (10 PCs within each set, LD-pruned ADSP genotypes) + covariates  3 GWAS array per ancestry (plink2, MAF >= 0.01; AD logistic firth-fallback,
# MEM/EXF/LAN linear; Age + Sex + 10 PCs; Asian AD only)  4 summary statistics -> prs/c7/sst/fa{g}_{AD,MEM,EXF,LAN}.tsv (295 sst)
# Usage: bash scripts/294_fa_chain.sh KINGJOBS   (colon-separated KING job ids for the other cohorts)
set -euo pipefail
R=/path/to/project; cd $R; L=$R/logs/fa; mkdir -p $L gwas/fa
P2=plink2; B="sbatch --parsable -p ondemand"
C8="--constraint=cpu8mem64b|cpu8mem64a|cpu16mem128a|cpu16mem128b -c 8"; C16="--constraint=cpu16mem128b|cpu16mem128a|cpu32mem256b|cpu32mem256a -c 16"
km=$($B -d afterok:151033 $C16 -t 04:00:00 -J fa_king_mhas -o $L/king_mhas.%j.out --wrap "python3 scripts/291_fa_king.py mhas c7/hm3geno/mhas_all")
st=$($B -d afterok:$1:$km $C8 -t 01:00:00 -J fa_sets -o $L/sets.%j.out --wrap "python3 scripts/290_fa_sets.py final")
SETS="faNHW_ad faNHW_cog faNHB_ad faNHB_cog faHispanic_ad faHispanic_cog faAsian_ad"
p=$($B -d afterok:$st $C8 -t 04:00:00 -J fa_pca -o $L/pca.%j.out --wrap "set -e; for s in $SETS; do $P2 --pfile geno/adsp/all_pruned --keep data/fa/\$s.keep --pca 10 --threads 8 --out data/fa/\$s.pca; python3 scripts/295_fa_post.py covar \$s; done")
CN="--covar-name Age,Female,PC1-PC10 --covar-variance-standardize --threads 8 --memory 56000 --maf 0.01"
GJ=""
for g in NHW NHB Hispanic Asian; do
  COG="$P2 --pfile geno/adsp/chr\$c --keep data/fa/fa${g}_cog.keep --pheno data/fa/fa${g}_cog.pheno --pheno-name MEM,EXF,LAN --covar data/fa/fa${g}_cog.covar $CN --glm hide-covar --out gwas/fa/${g}_cog_chr\$c"
  [ $g = Asian ] && COG="true"
  j=$($B -d afterok:$p $C8 -t 12:00:00 --array 1-22 -J fa_gwas_$g -o $L/gwas_$g.%A_%a.out --wrap "set -e; c=\$SLURM_ARRAY_TASK_ID; \
$P2 --pfile geno/adsp/chr\$c --keep data/fa/fa${g}_ad.keep --pheno data/fa/fa${g}_ad.pheno --covar data/fa/fa${g}_ad.covar $CN --glm hide-covar firth-fallback --out gwas/fa/${g}_ad_chr\$c; $COG")
  s=$($B -d afterok:$j $C8 -t 02:00:00 -J fa_sst_$g -o $L/sst_$g.%j.out --wrap "python3 scripts/295_fa_post.py sst $g")
  GJ="$GJ $g:gwas=$j,sst=$s"
done
echo "$(date '+%F %T') 294_fa_chain: full-ADSP (Set A + Set B) GWAS all ancestries; king_mhas $km sets $st pca $p$GJ (logs/fa)" | tee -a results/JOBS.txt
