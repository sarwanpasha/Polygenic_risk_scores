#!/usr/bin/env python3
# Final analysis sets (v2). Set A = training (cognition, no covariates). Set B = testing (AD case/control + Age, Sex, Education).
import pandas as pd, numpy as np, os
R='/path/to/project/'
D='/path/to/data/ADSP/'
U='/path/to/data/READD_ADSP/wgs/Updated/PHENOTYPE/'
FAM='/path/to/data/ADSP_R5/plink/All_ADSP_R5/merged_common_all_chr.fam'
os.makedirs(R+'data/final',exist_ok=True)
F=R+'data/final/'
L=[]
def log(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); L.append(s)
def age91(s):
    s=s.astype(str).str.strip()
    return pd.to_numeric(s.where(~s.str.fullmatch(r'90\+'),'91'),errors='coerce')

# ---------- overlap ADSP fam vs U19 WGS ----------
fam=pd.read_csv(FAM,sep=r'\s+',header=None,dtype=str)
u19ids=pd.read_csv(R+'data/u19/u19_wgs_ids.txt',header=None,dtype=str)[0]
fs=set(fam[1]); us=set(u19ids)
subj=lambda x:'-'.join(x.split('-')[1:3])   # e.g. MIA-UM013117
ov_exact=fs & us
fsub={subj(x):x for x in fs}; ov_sub={fsub[subj(x)] for x in us if subj(x) in fsub}
log('## Sample overlap ADSP R5 WGS vs U19 WGS')
log(f'- exact WGS ID overlap: {len(ov_exact)}; same subject code (site-subject) overlap: {len(ov_sub)}')
drop_adsp=ov_exact|ov_sub   # removed from ALL ADSP sets (train and test) to avoid leakage
pd.Series(sorted(drop_adsp),dtype=str).to_csv(F+'overlap_adsp_ids_removed.txt',index=False,header=False)

# ---------- ADSP Set A (training; cognition only) ----------
A=pd.read_csv(R+'data/adsp/adsp_cog_latest.tsv',sep='\t',dtype={'SUBJID':str,'WGS_ID':str})
A=A[A.WGS_ID.notna() & ~A.WGS_ID.isin(drop_adsp)]
A=A.rename(columns={'PHC_MEM':'MEM','PHC_EXF':'EXF','PHC_LAN':'LAN'})
A.insert(0,'FID',A.WGS_ID); A.insert(1,'IID',A.WGS_ID)
A[['FID','IID','MEM','EXF','LAN']].to_csv(F+'adsp_setA.pheno',sep='\t',index=False,na_rep='NA')
A[['IID','Ancestry']].to_csv(F+'adsp_setA_ancestry.tsv',sep='\t',index=False)
log('## ADSP Set A (TRAINING; cognitive composites, latest visit; no covariates)')
log(f'- N with WGS: {len(A)}; MEM {A.MEM.notna().sum()}, EXF {A.EXF.notna().sum()}, LAN {A.LAN.notna().sum()}')
log(f'- ancestry: {A.Ancestry.value_counts().to_dict()}')
nhw=A[A.Ancestry=='NHW'].IID.sample(n=min(5000,(A.Ancestry=='NHW').sum()),random_state=1)
pd.DataFrame({'FID':nhw,'IID':nhw}).to_csv(F+'ldref_adsp_nhw5k.keep',sep='\t',index=False,header=False)
ra=A.IID.sample(n=min(5000,len(A)),random_state=1)
pd.DataFrame({'FID':ra,'IID':ra}).to_csv(F+'ldref_adsp_setA5k.keep',sep='\t',index=False,header=False)

# ---------- ADSP Set B (testing; AD case/control + Age, Sex, Education) ----------
B=pd.read_csv(R+'data/adsp/adsp_cc_cog.tsv',sep='\t',dtype={'SUBJID':str,'WGS_ID':str})
B=B[B.WGS_ID.notna() & ~B.WGS_ID.isin(drop_adsp)].copy()
B['AD']=B.AD.astype(int); B['Female']=(B.Sex==2).astype(float).where(B.Sex.notna())
B.insert(0,'IID',B.WGS_ID)
B[['IID','AD','Age','Female','Education','Ancestry']].to_csv(F+'adsp_setB.tsv',sep='\t',index=False,na_rep='NA')
log('## ADSP Set B (TESTING; AD case/control; covariates Age, Sex, Education)')
log(f'- N with WGS: {len(B)}; cases {int(B.AD.sum())}, controls {int((B.AD==0).sum())}')
log(f'- non-missing Age {B.Age.notna().sum()}, Sex {B.Female.notna().sum()}, Education {B.Education.notna().sum()}')
log(f'- ancestry: {B.Ancestry.value_counts().to_dict()}')

# ---------- ADSP AD-GWAS training set (Experiment 4) ----------
cc=pd.read_csv(D+'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv',low_memory=False)
sm=pd.read_csv(D+'SampleManifest_DS_2024.11.22_ALL.csv',low_memory=False)
wgs=(sm[sm.SampleID.isin(fs)].sort_values('SampleID').drop_duplicates('SUBJID')[['SUBJID','SampleID']])
W=dict(zip(wgs.SUBJID.astype(str),wgs.SampleID))
cc['Age']=age91(cc.Age); cc['AD']=pd.to_numeric(cc.AD,errors='coerce')
cc['WGS_ID']=cc.IID.astype(str).map(W)
G=cc[cc.WGS_ID.notna() & cc.AD.isin([0,1]) & cc.Age.notna()].copy()
G=G[((G.AD==1)&(G.Age>=60))|((G.AD==0)&(G.Age>=65))]
G=G[~G.WGS_ID.isin(drop_adsp)].drop_duplicates('WGS_ID')
G['AD12']=(G.AD+1).astype(int)
pd.DataFrame({'FID':G.WGS_ID,'IID':G.WGS_ID,'AD':G.AD12}).to_csv(F+'adsp_adgwas.pheno',sep='\t',index=False)
log('## ADSP AD-GWAS training set (Experiment 4 only; all CC WGS, cases>=60, controls>=65)')
log(f'- N {len(G)}; cases {int(G.AD.sum())}, controls {int((G.AD==0).sum())}')

keep=sorted(set(A.IID)|set(B.IID)|set(G.WGS_ID))
pd.DataFrame({'FID':keep,'IID':keep}).to_csv(F+'adsp_keep_all.txt',sep='\t',index=False,header=False)
log(f'- ADSP genotype extraction union (Set A + Set B + AD-GWAS): {len(keep)}')

# ---------- U19 ----------
P=pd.read_csv(R+'data/u19/u19_pheno_all.tsv',sep='\t',dtype=str)
x=pd.ExcelFile(U+'PowerBITablesDataRelease_May11_2026.xlsx')
td=x.parse('TestData',dtype=str); td.columns=[c.strip() for c in td.columns]
M=['Moca_Recall','Moca_Language','Moca_Exec_VSP']
for c in M: td[c]=pd.to_numeric(td[c],errors='coerce')
log('## U19')
log(f'- TestData rows {len(td)}, unique Record_ID {td.Record_ID.nunique()}')
td['nm']=td[M].notna().sum(1)
td=td.sort_values(['Record_ID','nm']).drop_duplicates('Record_ID',keep='last')
P=P.merge(td[['Record_ID']+M],on='Record_ID',how='left')
for c in ['Age_exam','AOO_n','Education']: P[c]=pd.to_numeric(P[c],errors='coerce')
P['Age_exam']=P.Age_exam.where(P.Age_exam<90,91); P['AOO_n']=P.AOO_n.where(P.AOO_n<90,91)
P=P[P.Case_Control.isin(['Case','Control']) & P.WGS_ID.notna()].copy()
P['AD']=(P.Case_Control=='Case').astype(int)
P['Age']=P.AOO_n.where(P.AD==1).fillna(P.Age_exam)
P=P[((P.AD==1)&(P.Age>=60))|((P.AD==0)&(P.Age>=65))]
P=P.drop_duplicates('WGS_ID')
P['Female']=P.sex.map({'F':1.0,'M':0.0})
P['IID']=P.WGS_ID
log(f'- Case/Control only, WGS-matched, age filter: N {len(P)} (cases {int(P.AD.sum())}, controls {int((P.AD==0).sum())})')
UA=P[P[M].notna().any(axis=1)]
UA.assign(FID=UA.IID)[['FID','IID']+M].to_csv(F+'u19_setA.pheno',sep='\t',index=False,na_rep='NA')
log('## U19 Set A (TRAINING; MoCA subscores, Case/Control only; no covariates)')
log(f'- N {len(UA)}; Recall {UA.Moca_Recall.notna().sum()}, Language {UA.Moca_Language.notna().sum()}, Exec_VSP {UA.Moca_Exec_VSP.notna().sum()}, all three {UA[M].notna().all(1).sum()}; cases {int(UA.AD.sum())}, controls {int((UA.AD==0).sum())}')
P[['IID','AD','Age','Female','Education','Ethnicity','Race']].to_csv(F+'u19_setB.tsv',sep='\t',index=False,na_rep='NA')
log('## U19 Set B (TESTING; AD case/control; covariates Age, Sex, Education)')
log(f'- N {len(P)}; cases {int(P.AD.sum())}, controls {int((P.AD==0).sum())}')
log(f'- non-missing Age {P.Age.notna().sum()}, Sex {P.Female.notna().sum()}, Education {P.Education.notna().sum()}')
log(f'- Ethnicity: {P.Ethnicity.value_counts().to_dict()}')
pd.DataFrame({'FID':P.IID,'IID':P.IID,'AD':P.AD+1}).to_csv(F+'u19_adgwas.pheno',sep='\t',index=False)
log('- U19 AD-GWAS training set (Experiment 4) = U19 Set B samples')
log('## Note: U19 Set A and Set B overlap by design (same Case/Control people); they are never used as train and test together.')

with open(R+'results/01_pheno_counts.md','a') as f:
    f.write('\n\n# FINAL ANALYSIS SETS v2 (Set A = training, Set B = testing)\n'+'\n'.join(L)+'\n')
print('DONE')
