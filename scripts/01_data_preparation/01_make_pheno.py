import pandas as pd, numpy as np, re, gzip, glob, os
pd.set_option('display.width',220); pd.set_option('display.max_columns',40)
D='/path/to/data/ADSP/'
O='/path/to/project/data/'
FAM='/path/to/data/ADSP_R5/plink/All_ADSP_R5/merged_common_all_chr.fam'
TR=['PHC_MEM','PHC_EXF','PHC_LAN']
def sec(t): print('\n'+'#'*15,t,'#'*15,flush=True)
def age91(s):
    s=s.astype(str).str.strip()
    return pd.to_numeric(s.where(~s.str.fullmatch(r'90\+'),'91'),errors='coerce')
def anc(race,eth):   # race/eth already harmonised to labels
    if eth=='Hispanic': return 'Hispanic'
    if eth!='NonHispanic': return 'Unknown'
    return {'White':'NHW','Black':'NHB','Asian':'Asian'}.get(race,'Other')

# ---------------- load ----------------
cc=pd.read_csv(D+'ADSPCaseControlPhenotypes_DS_2024.11.22_ALL.csv',low_memory=False)
cg=pd.read_csv(D+'ADSP-PHC-Cognition_DS_2024.12.16_ALL.csv',low_memory=False)
sm=pd.read_csv(D+'SampleManifest_DS_2024.11.22_ALL.csv',low_memory=False)
fam=pd.read_csv(FAM,sep=r'\s+',header=None,dtype=str)
fs=set(fam[1])
wgs=(sm[sm.SampleID.isin(fs)].sort_values('SampleID').drop_duplicates('SUBJID')[['SUBJID','SampleID']]
     .rename(columns={'SampleID':'WGS_ID'}))
W=dict(zip(wgs.SUBJID,wgs.WGS_ID))

cg['Age_visit']=age91(cg.PHC_Age_Cognition)
cg['ntr']=cg[TR].notna().sum(axis=1)
cg=cg[cg.ntr>0].copy()                                   # visits with >=1 composite
cg['Sex']=cg.PHC_Sex.map({1:1,2:2})                       # PLINK: 1=M 2=F
cg['Education']=pd.to_numeric(cg.PHC_Education,errors='coerce')
rmap_phc={5:'White',3:'Black',2:'Asian',1:'AIAN',4:'NHPI',6:'Other'}
cg['Race_lab']=cg.PHC_Race.map(rmap_phc); cg['Eth_lab']=cg.PHC_Ethnicity.map({1:'Hispanic',2:'NonHispanic'})
cg=cg.sort_values(['SUBJID','PHC_Visit','Age_visit'])

cc['Age']=age91(cc.Age)
cc['Sex_cc']=cc.Sex.map({0:1,1:2})
rmap_cc={5:'White',4:'Black',2:'Asian',1:'AIAN',3:'NHPI',6:'Other'}
cc['Race_cc']=cc.Race.map(rmap_cc); cc['Eth_cc']=cc.Ethnicity.map({1:'Hispanic',0:'NonHispanic'})

def report(df,name,idcol='SUBJID',adcol=None):
    df=df.copy(); df['WGS_ID']=df[idcol].map(W)
    m=df[df.WGS_ID.notna()]
    print(f'\n[{name}]  N={len(df)}  WGS-matched={len(m)}')
    for t in TR: print(f'    {t}: N={df[t].notna().sum()}  WGS={m[t].notna().sum()}')
    print('    all 3 traits:',int((df[TR].notna().all(1)).sum()),' WGS:',int((m[TR].notna().all(1)).sum()))
    if adcol: print('    WGS cases/controls:',m[adcol].value_counts().to_dict())
    print('    WGS by ancestry:',m.Ancestry.value_counts().to_dict())
    print('    WGS covariates non-missing  Age:',int(m.Age.notna().sum()),' Sex:',int(m.Sex.notna().sum()),' Education:',int(m.Education.notna().sum()))
    return df

# ======== SET A: cognition only, latest visit ========
sec('SET A  cognition only, latest visit')
A=cg.groupby('SUBJID',as_index=False).last()
A['Age']=A.Age_visit
A['Ancestry']=[anc(r,e) for r,e in zip(A.Race_lab,A.Eth_lab)]
n0=len(A)
A['dx_case']=A.PHC_Diagnosis==3
A=A[((A.dx_case)&(A.Age>=60))|((~A.dx_case)&(A.Age>=65))]
print(f'subjects with >=1 composite: {n0} | after age filter (AD dx at visit >=60, else >=65): {len(A)}')
print('PHC_Diagnosis at chosen visit:',A.PHC_Diagnosis.value_counts(dropna=False).to_dict())
A=report(A,'SET A')
A[['SUBJID','WGS_ID','Study','PHC_Visit','Age','Sex','Education','PHC_Diagnosis','Ancestry']+TR].to_csv(O+'adsp/adsp_cog_latest.tsv',sep='\t',index=False)

# ======== SET B: merged CC + cognition ========
sec('SET B  case/control + cognition')
cc2=cc[cc.AD.isin([0,1])].rename(columns={'IID':'SUBJID'})
M=cg.merge(cc2[['SUBJID','AD','Age','Sex_cc','Race_cc','Eth_cc','Cohort','Braak']],on='SUBJID',how='inner')
print('CC subjects with AD 0/1:',len(cc2),'| of them with >=1 cognition visit:',M.SUBJID.nunique())
rows=[]; fb=0; ctrl_dx3=0
for sid,g in M.groupby('SUBJID',sort=False):
    ad=g.AD.iloc[0]
    if ad==1:
        c=g[g.PHC_Diagnosis==3]
        if len(c): r=c.iloc[0]
        else:
            fb+=1; aao=g.Age.iloc[0]
            r=g.iloc[(g.Age_visit-aao).abs().argsort().iloc[0]] if pd.notna(aao) else g.iloc[-1]
    else:
        r=g.iloc[-1]; ctrl_dx3+=int((g.PHC_Diagnosis==3).any())
    rows.append(r)
B=pd.DataFrame(rows)
B['Sex']=B.Sex_cc.fillna(B.Sex)
B['Ancestry']=[anc(r,e) for r,e in zip(B.Race_cc,B.Eth_cc)]
print(f'cases with no AD-dementia visit (fallback = visit closest to age at onset): {fb}')
print(f'controls with an AD-dementia visit somewhere in cognition data (kept as controls): {ctrl_dx3}')
n0=len(B)
B=B[((B.AD==1)&(B.Age>=60))|((B.AD==0)&(B.Age>=65))]
print(f'merged subjects: {n0} | after age filter (cases>=60, controls>=65 on CC Age): {len(B)}  cases={int((B.AD==1).sum())} controls={int((B.AD==0).sum())}')
B=report(B,'SET B',adcol='AD')
B[['SUBJID','WGS_ID','Cohort','PHC_Visit','Age','Age_visit','Sex','Education','AD','PHC_Diagnosis','Ancestry']+TR].to_csv(O+'adsp/adsp_cc_cog.tsv',sep='\t',index=False)

# ======== SET C: neuropathology ========
sec('SET C  neuropathology')
print('neuropath variables in CC file: Braak (AUTOPSY is all NA in this release)')
br=cc[cc.Braak.notna()].rename(columns={'IID':'SUBJID'})
print('Braak available:',len(br),'| stage:',br.Braak.value_counts().sort_index().to_dict())
br['WGS_ID']=br.SUBJID.map(W)
print('Braak + WGS (no cognition requirement):',int(br.WGS_ID.notna().sum()))
C=cg.groupby('SUBJID',as_index=False).last().merge(br[['SUBJID','Braak','AD','Age','Sex_cc','Race_cc','Eth_cc','Cohort']],on='SUBJID')
C['Sex']=C.Sex_cc.fillna(C.Sex)
C['Ancestry']=[anc(r,e) for r,e in zip(C.Race_cc,C.Eth_cc)]
print('  CC Age missing in Braak+cog set:',int(C.Age.isna().sum()),'-> using cognition visit age for those')
C['Age']=C.Age.fillna(C.Age_visit)
n0=len(C)
C=C[((C.AD==1)&(C.Age>=60))|((C.AD!=1)&(C.Age>=65))]
print(f'Braak + cognition (latest visit): {n0} | after age filter: {len(C)}')
C=report(C,'SET C Braak',adcol='Braak')
C[['SUBJID','WGS_ID','Cohort','PHC_Visit','Age','Age_visit','Sex','Education','AD','Braak','Ancestry']+TR].to_csv(O+'adsp/adsp_braak_cog.tsv',sep='\t',index=False)

# ======== U19 ========
sec('U19')
U='/path/to/data/READD_ADSP/wgs/Updated/'
x=pd.ExcelFile(U+'PHENOTYPE/PowerBITablesDataRelease_May11_2026.xlsx')
dem=x.parse('Demographics',dtype=str); cdx=x.parse('CDX',dtype=str); td=x.parse('TestData',dtype=str)
td.columns=[c.replace(' ','') for c in td.columns]
for nm,d in [('Demographics',dem),('CDX',cdx),('TestData',td)]:
    print(nm,d.shape,'unique Record_ID',d.Record_ID.nunique())
for c in ['sex','Ethnicity','Race']: print('  dem',c,':',dem[c].value_counts(dropna=False).head(12).to_dict())
for c in ['CDX','Case_Control','AlgoAllDX']: print('  cdx',c,':',cdx[c].value_counts(dropna=False).head(12).to_dict())
print('  age_at_subject non-numeric:',sorted({v for v in dem.age_at_subject.astype(str) if not re.fullmatch(r'\d+(\.\d+)?',v)})[:10])
print('  AOO non-numeric:',sorted({v for v in cdx.AOO.astype(str) if not re.fullmatch(r'\d+(\.\d+)?',v)})[:10])
Z={'MEM':['ZCraftImm_Verb','ZCraftDel_Verb','ZWordList_Imm','ZWordList_Del','ZBensonDelay'],
   'EXF':['ZTrailA','ZTrailB','ZNumbForwardCorrect','ZNumbBackCorrect','ZVerbalF+L'],
   'LAN':['ZAnimals','ZVegetables','ZMINT']}
for k,v in Z.items():
    for c in v: td[c]=pd.to_numeric(td.get(c),errors='coerce')
td['ZMoca_Total']=pd.to_numeric(td.ZMoca_Total,errors='coerce')
print('  correlation of each z-score with ZMoca_Total (negative => reverse-scored):')
for k,v in Z.items():
    print('   ',k,{c:round(td[c].corr(td.ZMoca_Total),2) for c in v})
    for c in v:
        if td[c].corr(td.ZMoca_Total)<0: td[c]=-td[c]
    td['U19_'+k]=td[v].mean(axis=1,skipna=True)
mp=pd.read_csv(U+'PHENOTYPE/U19_master_ID_map_file.2026May04.csv',dtype=str)
ids=pd.read_csv(O+'u19/u19_wgs_ids.txt',header=None,dtype=str)[0]
S=set(ids)
mp=mp[mp.ADSP_WGS_ID.isin(S)].drop_duplicates('REDCAP_RECORD_ID')
P=dem.merge(cdx,on='Record_ID',how='left').merge(td[['Record_ID','U19_MEM','U19_EXF','U19_LAN']],on='Record_ID',how='left')
P['Age_exam']=age91(P.age_at_subject); P['AOO_n']=age91(P.AOO)
P['Education']=pd.to_numeric(P.year_edu_pif,errors='coerce')
P['WGS_ID']=P.Record_ID.map(dict(zip(mp.REDCAP_RECORD_ID,mp.ADSP_WGS_ID)))
print(f'\nU19 pheno records: {len(P)} | WGS VCF samples: {len(S)} | ID-map rows matching VCF: {len(mp)} | pheno matched to WGS: {int(P.WGS_ID.notna().sum())}')
P.to_csv(O+'u19/u19_pheno_all.tsv',sep='\t',index=False)
UT=['U19_MEM','U19_EXF','U19_LAN']
P['Sex']=P.sex.map({'M':1,'F':2})
P['AD']=P.Case_Control.map({'Case':1,'Control':0})
P['Age']=np.where(P.AD==1, P.AOO_n.fillna(P.Age_exam), P.Age_exam)
P['Ancestry']=np.where(P.Ethnicity=='HI','Hispanic',np.where(P.Ethnicity!='NH','Unknown',
              np.where(P.Race=='BL','NHB',np.where(P.Race=='WH','NHW',np.where(P.Race=='AS','Asian','Other')))))
P=P[P[UT].notna().any(axis=1)]
print('U19 pheno records with >=1 composite:',len(P),'| WGS-matched:',int(P.WGS_ID.notna().sum()))
n0=len(P)
P=P[((P.AD==1)&(P.Age>=60))|((P.AD!=1)&(P.Age>=65))]
print(f'after age filter (AD cases >=60 on age at onset, everyone else >=65 on exam age): {len(P)}')
P.to_csv(O+'u19/u19_cog.tsv',sep='\t',index=False)
m=P[P.WGS_ID.notna()]
print(f'\n[U19]  N={len(P)}  WGS-matched={len(m)}')
for t in UT: print(f'    {t}: N={P[t].notna().sum()}  WGS={m[t].notna().sum()}')
print('    all 3 traits:',int(P[UT].notna().all(1).sum()),' WGS:',int(m[UT].notna().all(1).sum()))
print('    WGS Case_Control:',m.Case_Control.value_counts(dropna=False).to_dict())
print('    WGS by ancestry:',m.Ancestry.value_counts().to_dict())
print('    WGS covariates non-missing  Age:',int(m.Age.notna().sum()),' Sex:',int(m.Sex.notna().sum()),' Education:',int(m.Education.notna().sum()))
m[['Record_ID','WGS_ID','Age','Age_exam','AOO_n','Sex','Education','AD','Case_Control','Ancestry']+UT].to_csv(O+'u19/u19_cog_wgs.tsv',sep='\t',index=False)
print('\nDONE',flush=True)
