#!/bin/bash
# Runs every example on the dummy data and prints one summary line per method. Set the tool paths first, for example:
#   export PLINK2=plink2 PLINK=plink PRSICE=PRSice_linux PRSCS=/opt/PRScs/PRScs.py GCTB=gctb LDAK=ldak \
#          MTAG=/opt/mtag/mtag.py MTAG_PY=python2 SMTPRED=/opt/smtpred/smtpred.py SMTPRED_PY=python2 MTPGS=mtPGS_int_only
# A failing step is reported and the remaining examples still run.
cd "$(dirname "$0")"
run() { echo "=== $1"; if bash -c "$2" > out/log_$1.txt 2>&1; then echo "    OK"; else echo "    FAILED (see out/log_$1.txt)"; tail -5 out/log_$1.txt; fi; }
mkdir -p out
run prepare  "bash 00_prepare_dummy_data.sh"
run gwas     "bash 01_gwas_plink2.sh"
run prsice2  "bash 02_prsice2.sh"
run bigsnpr  "bash 03_lassosum2_ldpred2.sh"
run prscs    "TRAITS='AD MEM EXF LAN' bash 04_prscs.sh"
run sbayesrc "bash 05_sbayesrc.sh"
run megaprs  "bash 06_megaprs.sh"
run mtag     "bash 07_mtag.sh"
run wmt      "bash 08_wmt_sblup.sh"
run mtpgs    "bash 09_mtpgs.sh"
run mrmash   "bash 10_mrmash.sh"
python3 - <<'PY'
import glob, pandas as pd
rows = []
for f in sorted(glob.glob('out/*/eval*_AD_vs_MEM.tsv')):
    d = pd.read_csv(f, sep='\t').iloc[0]; rows.append(dict(method=f.split('/')[1] + ('' if 'eval_AD' in f else ' ' + f.split('eval_')[1].split('_AD')[0]),
        AUC_AD_score=round(d.AUC_PRS, 3), AUC_MEM_score=round(d.AUC_compare, 3), dAUC=round(d.dAUC_vs_compare, 3), p_paired=f'{d.p_paired_DeLong:.2g}',
        AUC_base=round(d.AUC_base, 3), AUC_full=round(d.AUC_full, 3)))
print(pd.DataFrame(rows).to_string(index=False) if rows else 'no evaluation outputs')
PY
