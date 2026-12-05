#!/bin/bash
#SBATCH --partition=ondemand
#SBATCH --constraint=cpu16mem128b
#SBATCH --cpus-per-task=16
#SBATCH --time=12:00:00
# SBayesRC resources. EUR and EAS: official UKB HapMap3 eigen LD (GCTB website; rsID). AMR: no official panel, so LD eigen
# matrices are built with GCTB from the U19 LD reference (ldref/amr, renamed to rsID) using 4 cM blocks lifted to GRCh38.
# Also writes A1 frequencies of each LD reference panel (used to fill the freq column of the .ma files).
set -euo pipefail
R=/path/to/project; G=$R/tools/gctb/gctb_2.5.5_Linux/gctb; S=$R/tools/sbrc; P2=plink2; P1=plink
chmod +x $G
python3 - <<'EOF'
import pandas as pd
R='/path/to/project/'; h=pd.read_csv(R+'ref/hm3_common.tsv',sep='\t',dtype=str)
h[['ID','rsid']].to_csv(R+'tools/sbrc/id2rs.txt',sep='\t',header=False,index=False); print(h.columns.tolist(),len(h))
EOF
for anc in eur amr eas; do
  mkdir -p $S/ref_$anc; L=$S/ref_$anc/mergelist.txt; : > $L
  for c in $(seq 1 22); do echo $R/ldref/$anc/chr$c >> $L; done
  [ -f $S/ref_$anc/all.bed ] || $P1 --merge-list $L --make-bed --memory 60000 --threads 16 --out $S/ref_$anc/all_id
  [ -f $S/ref_$anc/all.bed ] || $P1 --bfile $S/ref_$anc/all_id --update-name $S/id2rs.txt 2 1 --make-bed --memory 60000 --out $S/ref_$anc/all
  $P2 --bfile $S/ref_$anc/all --freq --threads 16 --out $S/ref_$anc/freq
done
if [ ! -d $S/ldm_amr_eigen_done ]; then
  cd $S
  $G --bfile ref_amr/all --make-block-ldm --block-info $R/ref/blocks/ref4cM_hg38.pos --out ldm_amr --thread 16
  $G --ldm ldm_amr --make-ldm-eigen --out ldm_amr --thread 16
  mkdir -p ldm_amr_eigen_done
fi
ls $S | head -30
echo PREP_DONE
