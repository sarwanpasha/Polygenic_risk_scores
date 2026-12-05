#!/usr/bin/env python3
# v2 (2026-11-22): copy with the APOE region KEPT (filter removed); outputs prs/c7/mtpgsa_work, prs/c7/mtpgsa_w (names mtpgsa_*).
# 7-cohort chapter: mtPGS (Xu, Ganesh, Zhou 2024) for one multi-trait set, generalised from 118_mtpgs.py: Vg from our LDSC h2/rg
# (h2 bounded [0.01, 0.5], rg clipped +/-0.95), Ve = phenotypic correlation of the training set - Vg (made positive definite);
# LD reference ldref/<anc>; Berisa EUR blocks lifted to GRCh38; C+T pre-step r2 0.2, p 1e-6. Usage: prep SET | run SET TARGET CHR | collect SET
import sys, os, subprocess, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import *
B = R + 'tools/mtpgs/mtPGS_int_only'; P1 = 'plink'
mode, st = sys.argv[1], sys.argv[2]; anc, PH, phf, lab = MT[st]; ld = LD[anc]
TR = [f'{st}_{"3MSE" if t == "MMSE3" else t}' for t in PH]; W = A + f'mtpgsa_work/{st}/'; os.makedirs(W, exist_ok=True)
def run(c):
    r = subprocess.run(c, shell=True, capture_output=True, text=True)
    if r.returncode: raise RuntimeError(c + r.stdout[-3000:] + r.stderr[-3000:])
    return r.stdout
def pd_fix(M, floor=1e-4):
    M = (M + M.T) / 2; v, U = np.linalg.eigh(M); return (U * np.maximum(v, floor)) @ U.T
if mode == 'prep':
    L = pd.read_csv(R + f'results/c7/ldsc_{st}.tsv', sep='\t'); k = len(TR)
    h2 = np.array([min(max(float(L[(L.analysis == 'h2') & (L.trait1 == t)].estimate.iloc[0]), 0.01), 0.5) for t in TR]); rg = np.eye(k)
    for i in range(k):
        for j in range(i + 1, k):
            x = L[(L.analysis == 'rg') & (((L.trait1 == TR[i]) & (L.trait2 == TR[j])) | ((L.trait1 == TR[j]) & (L.trait2 == TR[i])))].estimate
            rg[i, j] = rg[j, i] = float(np.clip(x.iloc[0] if len(x) else 0, -0.95, 0.95))
    Vg = pd_fix(np.outer(np.sqrt(h2), np.sqrt(h2)) * rg)
    ph = pd.read_csv(phf, sep='\t')[PH].apply(pd.to_numeric, errors='coerce'); Rp = np.nan_to_num(ph.corr().values, nan=0.0); np.fill_diagonal(Rp, 1.0); Ve = pd_fix(Rp - Vg)
    np.savetxt(W + 'v_g.txt', Vg, fmt='%.6f'); np.savetxt(W + 'v_e.txt', Ve, fmt='%.6f'); np.savetxt(W + 'r_p.txt', Rp, fmt='%.6f')
    fr = []
    for c in range(1, 23):
        run(f'{P1} --bfile {R}ldref/{ld}/chr{c} --freq --out {W}frq_chr{c}'); fr.append(pd.read_csv(W + f'frq_chr{c}.frq', sep=r'\s+'))
    fr = pd.concat(fr)[['SNP', 'A1', 'MAF']]; ns = []
    for t in TR:
        s = pd.read_csv(A + f'sst/{t}.tsv', sep='\t', dtype={'ID': str})
        s = s.merge(fr, left_on='ID', right_on='SNP')  # v2: APOE region kept
        s['af'] = np.where(s.a1 == s.A1, s.MAF, 1 - s.MAF); n = int(round(s.n_eff.median())); ns.append(n)
        g = pd.DataFrame({'chr': s.chr, 'rs': s.ID, 'ps': s.pos38, 'n_mis': 0, 'n_obs': s.n_eff.round().astype(int), 'allele1': s.a1, 'allele0': s.a0, 'af': s.af,
                          'beta': s.beta, 'se': s.beta_se, 'p_wald': s.p})
        for c in range(1, 23): g[g.chr == c].to_csv(W + f'{t}_chr{c}.assoc.txt', sep='\t', index=False)
    open(W + 'n.txt', 'w').write(' '.join(map(str, ns)))
    blk = pd.read_csv(R + 'ref/blocks/berisa_eur_hg38.mtpgs.txt', sep=r'\s+', header=None)
    for c in range(1, 23): blk[blk[0] == f'chr{c}'].to_csv(W + f'block_chr{c}.txt', sep='\t', header=False, index=False)
    print('PREP', st, 'h2', h2.round(3), 'rg', rg.round(2).tolist(), 'Rp', Rp.round(2).tolist(), 'n', ns)
elif mode == 'run':
    t, c = int(sys.argv[3]), int(sys.argv[4]); n = open(W + 'n.txt').read().split()
    ss = ' '.join(W + f'{x}_chr{c}.assoc.txt' for x in TR); outs = ' '.join(W + f'out_t{t}_chr{c}_k{i}' for i in range(len(TR)))
    o = run(f'{B} --summstat {ss} --n {" ".join(n)} --block {W}block_chr{c}.txt --target {t} --ref {R}ldref/{ld}/chr{c} --mafMax 0.8 '
            f'--vg {W}v_g.txt --ve {W}v_e.txt --r2 0.2 --pval 1e-6 --plink {P1} --c_t {W}ct_t{t}_chr{c} --output {outs}')
    open(W + f'log_t{t}_chr{c}.txt', 'w').write(o[-20000:]); print('RUN done', st, t, c)
else:
    os.makedirs(A + 'mtpgsa_w', exist_ok=True)
    for t, tr in enumerate(TR):
        L = []
        for c in range(1, 23):
            f = W + f'out_t{t}_chr{c}_k{t}.txt'
            if os.path.exists(f) and os.path.getsize(f) > 0: L.append(pd.read_csv(f, sep=r'\s+', header=None, names=['ID', 'A1', 'scaled', 'SCORE', 'large'], dtype={'ID': str}))
        assert len(L) == 22, f'{tr}: {len(L)} chromosomes'
        w = pd.concat(L); name = 'mtpgsa_' + tr
        w[['ID', 'A1', 'SCORE']].to_csv(A + f'mtpgsa_w/{name}.weights.tsv', sep='\t', index=False); print(name, len(w), 'large-effect', int(w.large.sum()))
