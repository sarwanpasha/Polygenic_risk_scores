#!/bin/bash
# Usage: 12_pca.sh adsp|u19   -> 10 PCs on LD-pruned common SNPs + APOE e4 dosage (rs429358 C allele)
#SBATCH --partition=ondemand
#SBATCH --constraint=cpu16mem128b
#SBATCH --cpus-per-task=16
#SBATCH --time=08:00:00
set -euo pipefail
C=$1
R=/path/to/project
P2=plink2
O=$R/geno/$C
for i in $(seq 1 22); do echo $O/chr${i}_pruned; done > $O/pruned_list.txt
$P2 --pmerge-list $O/pruned_list.txt pfile --threads 16 --memory 110000 --make-pgen --out $O/all_pruned
if [ "$C" == "adsp" ]; then APX="approx"; else APX=""; fi
$P2 --pfile $O/all_pruned --pca 10 $APX --threads 16 --memory 110000 --out $O/pca
printf "19:44908684:C:T\tC\n" > $O/apoe_allele.txt
$P2 --pfile $O/chr19 --snp 19:44908684:C:T --export A --export-allele $O/apoe_allele.txt --out $O/apoe_rs429358 || echo "APOE SNP not found"
echo DONE
