#!/bin/bash
# BaselineLD v2.2 annotation restricted to the SNPs of the U19 (AMR) eigen LD; SNPs absent from the annotation file
# (7,209 HM3 rsIDs) get Intercept = 1 and all functional annotations = 0, as GCTB instructs.
set -euo pipefail
S=/path/to/project/tools/sbrc
awk 'NR>1{print $2}' $S/ldm_amr/snp.info > $S/amr_snps.txt
awk -v OFS='\t' 'NR==FNR{need[$1]=1; next} FNR==1{print; nc=NF; next} ($1 in need){print; seen[$1]=1} END{for(s in need) if(!(s in seen)){printf "%s\t1",s; for(i=3;i<=nc;i++) printf "\t0"; printf "\n"}}' $S/amr_snps.txt $S/annot_baseline2.2.txt > $S/annot_amr.txt
head -1 $S/ldm_amr/snp.info; wc -l $S/amr_snps.txt $S/annot_amr.txt
