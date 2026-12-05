#!/bin/bash
# 7-cohort chapter: (a) ADSP NHB training GWAS (cognition MEM/EXF/LAN, AD) on WGS; (b) African-ancestry LD references for all tools:
# ldref/afr (bigsnpr, ADSP NHB <=5k not in the NHB test set), SBayesRC eigen LD (GCTB, 4 cM blocks) + BaselineLD annotation,
# MegaPRS correlations, PRS-CS 1KG AFR LD blocks (download). Every step is an sbatch job.
set -euo pipefail
R=/path/to/project; cd $R; L=$R/logs; B="sbatch --parsable -p ondemand"
P2=plink2; RL='export PATH=/path/to/R-4.5.2/bin:$PATH;'
s=$($B --constraint cpu8mem64b -c 8 -t 02:00:00 -J c7_nhb_sets -o $L/154_c7_nhb_sets.%j.out --wrap "python3 scripts/154_c7_adsp_nhb.py")
pc=$($B -d afterok:$s --constraint cpu8mem64b -c 8 -t 04:00:00 -J c7_nhb_pca -o $L/155_c7_nhb_pca.%j.out --wrap \
 "for k in c7/data/anc/adspNHB_*.keep; do n=\$(basename \$k .keep); $P2 --pfile geno/adsp/all_pruned --keep \$k --maf 0.01 --pca 10 approx --threads 8 --memory 56000 --out c7/data/anc/\$n.pca; done")
g=$($B -d afterok:$pc --constraint cpu8mem64b -c 8 -t 12:00:00 --array 1-22 -J c7_nhb_gwas -o $L/155_c7_nhb_gwas.%A_%a.out --wrap \
 "mkdir -p c7/gwas/adsp; c=\$SLURM_ARRAY_TASK_ID; for n in adspNHB_cog_disj adspNHB_ad_disj; do x=''; [[ \$n == *_ad_* ]] && x=firth-fallback; $P2 --pfile geno/adsp/chr\$c --keep c7/data/anc/\$n.keep --pheno c7/data/anc/\$n.pheno --covar c7/data/anc/\$n.pca.eigenvec --covar-name PC1-PC10 --covar-variance-standardize --maf 0.01 --glm hide-covar \$x --threads 8 --memory 56000 --out c7/gwas/adsp/\${n}_chr\$c; done")
l=$($B -d afterok:$s --constraint cpu8mem64b -c 8 -t 08:00:00 --array 1-22 -J c7_ldref_afr -o $L/155_c7_ldref_afr.%A_%a.out --wrap \
 "mkdir -p ldref/afr; c=\$SLURM_ARRAY_TASK_ID; $P2 --pfile geno/adsp/chr\$c --keep c7/ldref_keep/ldref_afr.keep --extract ref/hm3_common.ids --make-bed --threads 8 --out ldref/afr/chr\$c && $RL Rscript scripts/32_corr.R afr \$c")
b=$($B -d afterok:$l --constraint cpu16mem128b -c 16 -t 24:00:00 -J c7_sbrc_afr -o $L/155_c7_sbrc_afr.%j.out --wrap \
 "set -e; S=tools/sbrc; G=tools/gctb/gctb_2.5.5_Linux/gctb; mkdir -p \$S/ref_afr; : > \$S/ref_afr/mergelist.txt; for c in \$(seq 1 22); do echo ldref/afr/chr\$c >> \$S/ref_afr/mergelist.txt; done; \
 plink --merge-list \$S/ref_afr/mergelist.txt --make-bed --memory 60000 --threads 16 --out \$S/ref_afr/all_id; \
 plink --bfile \$S/ref_afr/all_id --update-name \$S/id2rs.txt 2 1 --make-bed --memory 60000 --out \$S/ref_afr/all; \
 $P2 --bfile \$S/ref_afr/all --freq --threads 16 --out \$S/ref_afr/freq; cd \$S; \$OLDPWD/\$G --bfile ref_afr/all --make-block-ldm --block-info $R/ref/blocks/ref4cM_hg38.pos --out ldm_afr --thread 16; \
 \$OLDPWD/\$G --ldm ldm_afr --make-ldm-eigen --out ldm_afr --thread 16; mkdir -p ldm_afr_eigen_done; \
 awk 'NR>1{print \$2}' ldm_afr/snp.info > afr_snps.txt; awk -v OFS='\t' 'NR==FNR{need[\$1]=1; next} FNR==1{print; nc=NF; next} (\$1 in need){print; seen[\$1]=1} END{for(s in need) if(!(s in seen)){printf \"%s\t1\",s; for(i=3;i<=nc;i++) printf \"\t0\"; printf \"\n\"}}' afr_snps.txt annot_baseline2.2.txt > annot_afr.txt; echo SBRC_AFR_DONE")
m=$($B -d afterok:$b --constraint cpu16mem128b -c 16 -t 12:00:00 -J c7_mega_afr -o $L/155_c7_mega_afr.%j.out --wrap "python3 scripts/116_megaprs.py cors afr")
d=$($B --constraint cpu8mem64b -c 2 -t 04:00:00 -J c7_prscs_afr -o $L/155_c7_prscs_afr.%j.out --wrap \
 "cd ref; [ -d ldblk_1kg_afr ] || { curl -fL -o ldblk_1kg_afr.tar.gz https://personal.broadinstitute.org/hhuang/public/PRS-CSx/Reference/1KG/ldblk_1kg_afr.tar.gz || curl -fL -o ldblk_1kg_afr.tar.gz 'https://www.dropbox.com/s/mq94h1q9uuhun1h/ldblk_1kg_afr.tar.gz?dl=1'; tar xzf ldblk_1kg_afr.tar.gz; }; ls ldblk_1kg_afr | head")
echo "$(date '+%F %T') 155_c7_nhb_afr.sh: nhb sets $s pca $pc gwas $g ldref_afr $l sbrc_afr $b mega_afr $m prscs_afr $d" | tee -a results/JOBS.txt
