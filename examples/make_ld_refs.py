#!/usr/bin/env python3
"""Build small LD reference files from the simulated reference panel (dummy/ref.*), for tools that expect
published reference files in a fixed format. With real data, use the files distributed with each tool instead.

  ldblk_1kg_dummy/   PRS-CS reference: ldblk_1kg_chr<c>.hdf5 (one group blk_<i> per LD block, datasets
                     'ldblk' = LD matrix and 'snplist' = SNP IDs) and snpinfo_1kg_hm3 (CHR SNP BP A1 A2 MAF).
                     Needs h5py (already a PRS-CS dependency).
  ldscores/          LD scores in LDSC format (<c>.l2.ldscore.gz, <c>.l2.M_5_50), used by MTAG (--ld_ref_panel).

Example: python make_ld_refs.py --ref dummy/ref --blocks dummy/blocks.txt --out dummy
"""
import argparse, gzip, os
import numpy as np, pandas as pd
from prs_utils import read_bed
ap = argparse.ArgumentParser(); ap.add_argument('--ref', default='dummy/ref'); ap.add_argument('--blocks', default='dummy/blocks.txt')
ap.add_argument('--out', default='dummy'); ap.add_argument('--no-prscs', action='store_true')
a = ap.parse_args()
G, bim, _ = read_bed(a.ref)
G = np.where(np.isnan(G), np.nanmean(G, 0), G)
X = (G - G.mean(0)) / G.std(0); n = X.shape[0]
blk = pd.read_csv(a.blocks, sep='\t')
pc = os.path.join(a.out, 'ldblk_1kg_dummy'); ls = os.path.join(a.out, 'ldscores'); os.makedirs(ls, exist_ok=True)
if not a.no_prscs:
    import h5py
    os.makedirs(pc, exist_ok=True)
    maf = np.minimum(G.mean(0) / 2, 1 - G.mean(0) / 2)
    pd.DataFrame({'CHR': bim.CHR, 'SNP': bim.SNP, 'BP': bim.BP, 'A1': bim.A1, 'A2': bim.A2, 'MAF': maf.round(4)}).to_csv(
        os.path.join(pc, 'snpinfo_1kg_hm3'), sep='\t', index=False)
for c in sorted(bim.CHR.unique()):
    rows = []; h5 = h5py.File(os.path.join(pc, f'ldblk_1kg_chr{c}.hdf5'), 'w') if not a.no_prscs else None
    for i, b in enumerate(blk[blk.chr == c].itertuples(), 1):
        idx = np.where((bim.CHR == c) & (bim.BP >= b.start) & (bim.BP < b.stop))[0]
        Rm = X[:, idx].T @ X[:, idx] / n
        if h5 is not None:
            g = h5.create_group(f'blk_{i}'); g.create_dataset('ldblk', data=Rm)
            g.create_dataset('snplist', data=np.array(bim.SNP.iloc[idx].tolist(), dtype='S'))
        r2 = Rm ** 2; r2 = r2 - (1 - r2) / (n - 2)            # bias-corrected r^2, as in LDSC
        rows.append(pd.DataFrame({'CHR': c, 'SNP': bim.SNP.iloc[idx].values, 'BP': bim.BP.iloc[idx].values, 'L2': r2.sum(1).round(3)}))
    if h5 is not None: h5.close()
    d = pd.concat(rows)
    with gzip.open(os.path.join(ls, f'{c}.l2.ldscore.gz'), 'wt') as f: d.to_csv(f, sep='\t', index=False)
    open(os.path.join(ls, f'{c}.l2.M_5_50'), 'w').write(f'{len(d)}\n'); open(os.path.join(ls, f'{c}.l2.M'), 'w').write(f'{len(d)}\n')
print('wrote', ls, '' if a.no_prscs else pc)
