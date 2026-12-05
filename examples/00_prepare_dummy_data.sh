#!/bin/bash
# Simulate the dummy data and build the derived inputs used by every example (Python 3 with numpy, scipy, pandas; h5py for PRS-CS).
set -euo pipefail
cd "$(dirname "$0")"
D=${D:-dummy}
python3 simulate_data.py --out $D
python3 format_sumstats.py --dir $D --out $D/fmt
python3 make_ld_refs.py --ref $D/ref --blocks $D/blocks.txt --out $D
python3 ldsc_lite.py --dir $D --ldscores $D/ldscores --out $D/ldsc.tsv
awk '{print $1"\t"$1}' $D/test.ids > $D/test.keep            # FID IID, for PLINK / PRSice-2
awk '{print $1"\t"$1}' $D/train.ids > $D/train.keep
