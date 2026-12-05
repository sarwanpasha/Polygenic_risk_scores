#!/bin/bash
# Download the updated Bellenguez et al. (Nat Genet 2026, s41588-026-02583-1) AD GWAS summary statistics from the GWAS Catalog:
# GCST90704646 (main), GCST90704647 (no-proxy), GCST90704648 (no-biobank). Raw file, metadata, md5 and the harmonised folder of each.
# Destination (dedicated folder): ext/bellenguez2026/<accession>/. md5 checked after download.
#SBATCH -p ondemand
#SBATCH --constraint=cpu8mem64b
#SBATCH -c 2
#SBATCH -t 06:00:00
set -uo pipefail
O=/path/to/project/ext/bellenguez2026; mkdir -p $O
B=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90704001-GCST90705000
for a in GCST90704646 GCST90704647 GCST90704648; do
  mkdir -p $O/$a/harmonised; cd $O/$a
  wget -q -c $B/$a/$a.tsv.gz $B/$a/$a.tsv.gz-meta.yaml $B/$a/md5sum.txt
  cd harmonised && wget -q -c -r -l1 -np -nd -R "index.html*" -e robots=off $B/$a/harmonised/ ; rm -f index.html* ; cd ..
done
cd $O; { for a in GCST90704646 GCST90704647 GCST90704648; do echo "== $a"; (cd $a && md5sum -c md5sum.txt 2>&1; ls -la . harmonised; [ -f harmonised/md5sum.txt ] && (cd harmonised && md5sum -c md5sum.txt 2>&1)); done; } > $O/DOWNLOAD_CHECK.txt
for a in GCST90704646 GCST90704647 GCST90704648; do echo "== $a" >> $O/DOWNLOAD_CHECK.txt; cat $a/$a.tsv.gz-meta.yaml >> $O/DOWNLOAD_CHECK.txt; zcat $a/$a.tsv.gz | head -3 >> $O/DOWNLOAD_CHECK.txt; done
echo "$(date '+%F %T') 213_dl_bellenguez2026.sh: GCST90704646/47/48 downloaded to $O (check: $O/DOWNLOAD_CHECK.txt)" >> /path/to/project/results/JOBS.txt
echo DONE
