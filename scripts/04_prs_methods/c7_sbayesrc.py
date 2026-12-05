# Copy of 84b_sbayesrc.py for the ancestry-matched runs (outputs under prs/c7/; the original script is unchanged).
#!/usr/bin/env python3
# SBayesRC (Zheng et al. 2024, GCTB 2.5.5) for one GWAS. Usage: 84b_sbayesrc.py NAME
# .ma = SNP(rsID) A1 A2 freq b se p N; freq from the ancestry-matched LD reference panel when the GWAS has none;
# N = effective N for case-control. Steps: --impute-summary, then --sbayes RC with BaselineLD v2.2 annotations
# (default chain 3000, burn-in 1000). Weights = A1Effect from .snpRes (per-allele), mapped back to chr:pos:a1:a2 IDs.
import sys, os, subprocess, pandas as pd, numpy as np
R='/path/to/project/'; S=R+'tools/sbrc/'; G=R+'tools/gctb/gctb_2.5.5_Linux/gctb'
nm=sys.argv[1]; anc=sys.argv[2]
LD={'eur':S+'ukbEUR_HM3','eas':S+'ukbEAS_HM3','amr':S+'ldm_amr','afr':S+'ldm_afr'}[anc]
W=R+f'prs/c7/sbayesrc_work/{nm}/'; os.makedirs(W,exist_ok=True); os.makedirs(R+'prs/c7/sbayesrc_w',exist_ok=True)
def run(c):
    print('RUN',c,flush=True); r=subprocess.run(c,shell=True,capture_output=True,text=True)
    open(W+'gctb.log','a').write(r.stdout[-20000:]+r.stderr[-5000:])
    if r.returncode: raise RuntimeError(c+r.stdout[-2000:]+r.stderr[-2000:])
ss=pd.read_csv(R+f'prs/c7/sst/{nm}.tsv',sep='\t',dtype={'ID':str})
h=pd.read_csv(R+'ref/hm3_common.tsv',sep='\t',dtype=str)[['ID','rsid']]
ss=ss.merge(h,on='ID')
fr=pd.read_csv(S+f'ref_{anc}/freq.afreq',sep='\t',dtype=str); fr['ALT_FREQS']=fr.ALT_FREQS.astype(float)
fr=fr.rename(columns={'ID':'rsid'})[['rsid','ALT','ALT_FREQS']]
ss=ss.merge(fr,on='rsid',how='inner'); ss['freq']=np.where(ss.a1==ss.ALT,ss.ALT_FREQS,1-ss.ALT_FREQS)
ma=pd.DataFrame({'SNP':ss.rsid,'A1':ss.a1,'A2':ss.a0,'freq':ss.freq,'b':ss.beta,'se':ss.beta_se,'p':ss.p,'N':ss.n_eff.round().astype(int)})
ma=ma.dropna().drop_duplicates('SNP',keep=False); ma.to_csv(W+f'{nm}.ma',sep=' ',index=False)
ldarg=f'--ldm-eigen {LD}'
run(f'{G} {ldarg} --gwas-summary {W}{nm}.ma --impute-summary --thread 16 --out {W}{nm}')
run(f'{G} {ldarg} --gwas-summary {W}{nm}.imputed.ma --annot {S}{"annot_"+anc+".txt" if anc in ("amr","afr") else "annot_baseline2.2.txt"} --sbayes RC --thread 16 --seed 1 --out {W}{nm}_sbrc')
r=pd.read_csv(W+f'{nm}_sbrc.snpRes',sep=r'\s+',dtype={'Name':str})
w=r.merge(h.rename(columns={'rsid':'Name'}),on='Name')
pd.DataFrame({'ID':w.ID,'A1':w.A1,'SCORE':w.A1Effect}).to_csv(R+f'prs/c7/sbayesrc_w/{nm}.weights.tsv',sep='\t',index=False)
print('DONE',nm,anc,'ma',len(ma),'snpRes',len(r),'mapped',len(w))
