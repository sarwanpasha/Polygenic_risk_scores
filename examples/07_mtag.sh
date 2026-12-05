#!/bin/bash
# MTAG (Turley et al. 2018) on the AD and three cognitive GWAS, then PRS-CS on the MTAG AD output (the "MTAG -> PRS-CS" method).
# MTAG needs Python 2.7 (MTAG_PY) and LD scores (here dummy/ldscores from make_ld_refs.py; with real data the eur_w_ld_chr files).
# MTAG = path to mtag.py (https://github.com/JonJala/mtag).
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; MTAG=${MTAG:-mtag/mtag.py}; MTAG_PY=${MTAG_PY:-python2}; PRSCS=${PRSCS:-PRScs/PRScs.py}; O=out/mtag; mkdir -p $O
$MTAG_PY -u $MTAG --sumstats $D/fmt/AD.mtag,$D/fmt/MEM.mtag,$D/fmt/EXF.mtag,$D/fmt/LAN.mtag --ld_ref_panel $D/ldscores/ \
  --out $O/mtag --n_min 0.0 --maf_min 0.01 --force --stream_stdout > $O/mtag.stdout
# GWAS-equivalent N of each MTAG trait, from the summary block of the MTAG log
NEQ=$(awk '/Summary of MTAG results/{f=1;c=0;next} f{c++; if(c>=3 && c<=6) print $NF}' $O/mtag.log | head -4 | tr '\n' ' ')
echo "GWAS-equivalent N (AD MEM EXF LAN): $NEQ"
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
k=0
for T in AD MEM EXF LAN; do k=$((k+1)); N=$(echo $NEQ | cut -d' ' -f$k | awk '{printf "%d", $1}')
  awk -F'\t' 'NR==1{print "SNP\tA1\tA2\tBETA\tP"; next}{print $1"\t"$4"\t"$5"\t"$(NF-3)"\t"$NF}' $O/mtag_trait_$k.txt > $O/$T.prscs
  for C in $(cut -f1 $D/geno.bim | sort -un); do python3 $PRSCS --ref_dir=$D/ldblk_1kg_dummy --bim_prefix=$D/geno --sst_file=$O/$T.prscs --n_gwas=$N --chrom=$C \
      --n_iter=400 --n_burnin=200 --seed=1 --out_dir=$O/$T > $O/${T}_prscs_chr$C.log; done
  cat $O/${T}_pst_eff_a1_b0.5_phiauto_chr*.txt | awk 'BEGIN{print "SNP\tA1\tMTAG_PRSCS"}{print $2"\t"$4"\t"$6}' > $O/$T.weights.tsv
  python3 score_prs.py --bfile $D/geno --weights $O/$T.weights.tsv --ids $D/test.ids --out $O/$T.scores.tsv
done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
