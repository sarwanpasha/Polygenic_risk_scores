#!/bin/bash
# mtPGS (Xu, Ganesh & Zhou 2024): multi-trait PGS for one target trait using the other traits, per chromosome and LD block.
# Inputs as in the pipeline: GEMMA-style summary statistics per trait and chromosome, genetic covariance Vg from LD score regression
# (h2 bounded to 0.01-0.5, rg to +/-0.95), residual covariance Ve = phenotypic correlation - Vg, LD reference per chromosome, LD blocks,
# clumping pre-step r2 0.2 and p 1e-6. MTPGS = path to the mtPGS_int_only binary (https://github.com/xuchang0201/mtPGS); PLINK = plink 1.9.
set -euo pipefail
cd "$(dirname "$0")"; D=${D:-dummy}; MTPGS=${MTPGS:-mtPGS_int_only}; PLINK=${PLINK:-plink}; O=out/mtpgs; mkdir -p $O
TR="AD MEM EXF LAN"
python3 - <<PY
import numpy as np, pandas as pd
def pdfix(M, f=1e-4):
    M = (M + M.T) / 2; v, U = np.linalg.eigh(M); return (U * np.maximum(v, f)) @ U.T
T = '$TR'.split(); L = pd.read_csv('$D/ldsc.tsv', sep='\t')
h2 = np.array([min(max(float(L[(L.analysis == 'h2') & (L.trait1 == t)].estimate.iloc[0]), 0.01), 0.5) for t in T]); rg = np.eye(len(T))
for i in range(len(T)):
    for j in range(i + 1, len(T)):
        rg[i, j] = rg[j, i] = np.clip(float(L[(L.analysis == 'rg') & (L.trait1 == T[i]) & (L.trait2 == T[j])].estimate.iloc[0]), -0.95, 0.95)
Vg = pdfix(np.outer(np.sqrt(h2), np.sqrt(h2)) * rg); Rp = pd.read_csv('$D/pheno.tsv', sep='\t')[T].corr().values
np.savetxt('$O/v_g.txt', Vg, fmt='%.6f'); np.savetxt('$O/v_e.txt', pdfix(Rp - Vg), fmt='%.6f')
b = pd.read_csv('$D/blocks.txt', sep='\t')
for c in b.chr.unique():
    b[b.chr == c].assign(chr='chr' + b[b.chr == c].chr.astype(str)).to_csv(f'$O/block_chr{c}.txt', sep='\t', header=False, index=False)
    for t in T:
        s = pd.read_csv(f'$D/fmt/{t}.assoc.txt', sep='\t'); s[s.chr == c].to_csv(f'$O/{t}_chr{c}.assoc.txt', sep='\t', index=False)
open('$O/n.txt', 'w').write(' '.join(str(int(pd.read_csv(f'$D/fmt/{t}.assoc.txt', sep='\t').n_obs.median())) for t in T))
PY
N=$(cat $O/n.txt)
for C in $(cut -f1 $D/geno.bim | sort -un); do $PLINK --bfile $D/ref --chr $C --make-bed --out $O/ref_chr$C > /dev/null; done
t=0
for T in $TR; do
  for C in $(cut -f1 $D/geno.bim | sort -un); do
    SS=$(for x in $TR; do printf "%s " $O/${x}_chr$C.assoc.txt; done); OUTS=$(for k in 0 1 2 3; do printf "%s " $O/out_t${t}_chr${C}_k$k; done)
    $MTPGS --summstat $SS --n $N --block $O/block_chr$C.txt --target $t --ref $O/ref_chr$C --mafMax 0.8 --vg $O/v_g.txt --ve $O/v_e.txt \
      --r2 0.2 --pval 1e-6 --plink $PLINK --c_t $O/ct_t${t}_chr$C --output $OUTS > $O/log_t${t}_chr$C.txt
  done
  cat $O/out_t${t}_chr*_k$t.txt | awk 'BEGIN{print "SNP\tA1\tmtPGS"}{print $1"\t"$2"\t"$4}' > $O/$T.weights.tsv
  python3 score_prs.py --bfile $D/geno --weights $O/$T.weights.tsv --ids $D/test.ids --out $O/$T.scores.tsv
  t=$((t+1))
done
python3 evaluate_prs.py --scores $O/AD.scores.tsv --pheno $D/pheno.tsv --ids $D/test.ids --outcome AD --sign 1 \
  --compare $O/MEM.scores.tsv --compare-sign -1 --out $O/eval_AD_vs_MEM.tsv
