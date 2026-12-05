#!/usr/bin/env python3
# Harmonised summary statistics on HM3-common variants for LDpred2 (prs/sst) and PRS-CS (prs/prscs_in)
import pandas as pd, numpy as np, os
R='/path/to/project/'
BELL='/path/to/home/Multi_Trait_PRS/mtPGS/Data/Bellenguez/bellenguez/assoc_files/Bellenguez_AD.assoc_chr{c}.txt'
os.makedirs(R+'prs/sst',exist_ok=True); os.makedirs(R+'prs/prscs_in',exist_ok=True)
hm=pd.read_csv(R+'ref/hm3_common.tsv',sep='\t',dtype={'ID':str})
NEFF={'adspAD':4/(1/10123+1/23653),'u19AD':4/(1/223+1/430)}
SRC={'adspMEM':('gwas/adsp/cog_chr{c}.MEM.glm.linear','lin'),'adspEXF':('gwas/adsp/cog_chr{c}.EXF.glm.linear','lin'),
     'adspLAN':('gwas/adsp/cog_chr{c}.LAN.glm.linear','lin'),'adspAD':('gwas/adsp/ad_chr{c}.AD.glm.logistic.hybrid','log'),
     'u19Recall':('gwas/u19/cog_chr{c}.Moca_Recall.glm.linear','lin'),'u19Language':('gwas/u19/cog_chr{c}.Moca_Language.glm.linear','lin'),
     'u19ExecVSP':('gwas/u19/cog_chr{c}.Moca_Exec_VSP.glm.linear','lin'),'u19AD':('gwas/u19/ad_chr{c}.AD.glm.logistic.hybrid','log'),
     'bell':(None,'gemma')}
rows=[]
for nm,(pat,kind) in SRC.items():
    L=[]
    for c in range(1,23):
        if kind=='gemma':
            d=pd.read_csv(BELL.format(c=c),sep='\t',usecols=['chr','ps','allele1','allele0','beta','se','p_wald','n_obs'],dtype={'allele1':str,'allele0':str})
            a=np.where(d.allele1<d.allele0,d.allele1,d.allele0); b=np.where(d.allele1<d.allele0,d.allele0,d.allele1)
            d['ID']=d.chr.astype(str)+':'+d.ps.astype(str)+':'+a+':'+b
            d=d.rename(columns={'allele1':'a1','allele0':'a0','se':'beta_se','p_wald':'p'})
            d['n_eff']=d.n_obs*4*0.1763*(1-0.1763)   # Neff = N*4*phi*(1-phi), phi=(39,106+46,828)/487,511
        else:
            d=pd.read_csv(R+pat.format(c=c),sep='\t'); d=d[d.ERRCODE=='.']
            if 'OR' in d: d['BETA']=np.log(d.OR); d['SE']=d['LOG(OR)_SE']
            al=d.ID.str.split(':',expand=True); d['a1']=d.A1; d['a0']=np.where(d.A1==al[2],al[3],al[2])
            d=d.rename(columns={'BETA':'beta','SE':'beta_se','P':'p'})
            d['n_eff']=NEFF.get(nm,np.nan); d.loc[d.n_eff.isna(),'n_eff']=d.OBS_CT
        L.append(d[['ID','a1','a0','beta','beta_se','p','n_eff']])
    d=pd.concat(L); d=d[np.isfinite(d.beta)&(d.beta_se>0)].drop_duplicates('ID',keep=False)
    d=d.merge(hm[['ID','rsid','chr','pos38']],on='ID')
    d[['ID','chr','pos38','a1','a0','beta','beta_se','p','n_eff']].to_csv(R+f'prs/sst/{nm}.tsv',sep='\t',index=False)
    d.rename(columns={'rsid':'SNP','a1':'A1','a0':'A2','beta':'BETA','beta_se':'SE'})[['SNP','A1','A2','BETA','SE']].to_csv(R+f'prs/prscs_in/{nm}.txt',sep='\t',index=False)
    n=int(round(d.n_eff.median())); open(R+f'prs/prscs_in/{nm}.n','w').write(str(n))
    rows.append(dict(name=nm,n_hm3_variants=len(d),n_gwas_used=n,min_p=d.p.min(),n_gws=int((d.p<5e-8).sum())))
    print(rows[-1],flush=True)
pd.DataFrame(rows).to_csv(R+'prs/sst/SUMMARY.tsv',sep='\t',index=False)
with open(R+'prs/prscs_tasks.txt','w') as f:
    for nm in SRC:
        for c in range(1,23): f.write(f"{nm} {c}\n")
