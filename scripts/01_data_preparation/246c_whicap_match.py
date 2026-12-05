#!/usr/bin/env python3
# WHICAP: build person-level AD case/control phenotype from the longitudinal xlsx and match to genotypes.
# Read-only on sources; writes only under PRS/c7/whicap/.
# Case  = any visit with dementia (CCD01=1) and AD reason (CCD03 in 1,2,3,5,6); Age = age at first AD visit, must be >= 60.
# Control = never demented at any visit (CCD01 never 1, no AD/dementia reason); Age = latest visit age, must be >= 65.
# Ages > 90 coded 91. Other dementias (non-AD reason) and people with dementia but no AD reason excluded.
import pandas as pd, numpy as np, glob, os
X='/path/to/home/Data/WHICAP/WHICAP_longitudinal_phenotypes.xlsx'
N='/path/to/lab/shared/collaborator/WHICAP_multipheno_analysis/'
R='/path/to/project/'; O=R+'c7/whicap/'
os.makedirs(O,exist_ok=True)
L=open(O+'match_report.txt','w')
def P(*a):
    print(*a,file=L); L.flush()
p=pd.read_excel(X,sheet_name=0,dtype=str).replace('.',np.nan)
for c in ['sex','age_eval','ethn','CCD01_Subject Demented','CCD03_DementiaReason','CDR','cohort']:
    p[c]=pd.to_numeric(p[c],errors='coerce')
p=p.rename(columns={'id_num':'IID','CCD01_Subject Demented':'DEM','CCD03_DementiaReason':'WHY'})
P('rows',len(p),'people',p.IID.nunique())
ADR={1,2,3,5,6}
p['isAD']=(p.DEM==1)&p.WHY.isin(ADR)
p['isOtherDem']=((p.DEM==1)&~p.WHY.isin(ADR))
p['assessed']=p.DEM.isin([0,1])
g=p.groupby('IID')
per=pd.DataFrame({
 'ethn':g.ethn.agg(lambda s: s.dropna().mode().iloc[0] if s.notna().any() else np.nan),
 'ethn_conflict':g.ethn.agg(lambda s: s.dropna().nunique()>1),
 'sex':g.sex.agg(lambda s: s.dropna().mode().iloc[0] if s.notna().any() else np.nan),
 'nvis':g.size(),'nassessed':g.assessed.sum(),
 'anyAD':g.isAD.any(),'anyOther':g.isOtherDem.any(),
 'ageFirstAD':p[p.isAD].groupby('IID').age_eval.min(),
 'ageLast':p[p.assessed].groupby('IID').age_eval.max(),
 'everDem':g.DEM.agg(lambda s:(s==1).any()),
 'lastCDR':p.sort_values('age_eval').groupby('IID').CDR.agg(lambda s: s.dropna().iloc[-1] if s.notna().any() else np.nan)})
per=per.reset_index()
P('\nethn (1 White,2 Black,3 Hisp,4 other):',per.ethn.value_counts(dropna=False).to_dict(),' conflicts:',int(per.ethn_conflict.sum()))
per['AD']=np.nan
per.loc[per.anyAD,'AD']=1
per.loc[(~per.everDem)&(per.nassessed>0),'AD']=0
per['Age']=np.where(per.AD==1,per.ageFirstAD,per.ageLast)
P('raw AD status all ethn:',per.AD.value_counts(dropna=False).to_dict(),' otherDementiaOnly:',int((per.everDem&~per.anyAD).sum()))
# genotypes (imputed array, MEGA_MERGE R2>=0.80 copy, hg38, chr:pos IDs)
fam=pd.read_csv(N+'plink_vcf_R2-80_modified_regions_mega_merge/chr22_output_modified.fam',sep=r'\s+',header=None,dtype=str)
P('\narray fam (mega_merge chr22):',len(fam),' FID==IID:',int((fam[0]==fam[1]).sum()),' dup IID:',int(fam[1].duplicated().sum()))
fams=[pd.read_csv(f,sep=r'\s+',header=None,dtype=str)[1] for f in sorted(glob.glob(N+'plink_vcf_R2-80_modified_regions_mega_merge/chr*_output_modified.fam'))]
P('fam files',len(fams),' all identical:',all(f.equals(fams[0]) for f in fams))
arr=set(fam[1])
per['array']=per.IID.isin(arr)
P('W-like IDs in array:',sum(1 for i in arr if i.startswith('W')),' matched to pheno:',int(per.array.sum()),' array W IDs w/o pheno:',len({i for i in arr if i.startswith('W')}-set(per.IID)))
# ADSP WGS via mapping
mp=pd.read_csv(N+'multipheno_processed_1/whicap_mapping',sep='\t',dtype=str)
ai=pd.read_csv(N+'multipheno_processed_1/ADSP_IID',sep='\t',dtype=str)
mp=mp.merge(ai,on='SUBJID',how='left')
w2s=mp.dropna(subset=['SampleID']).groupby('subject_key_original').SampleID.apply(list).to_dict()
per['adspWGS']=per.IID.isin(w2s)
def inset(f):
    s=set(pd.read_csv(f,sep=r'\s+',header=None,dtype=str,comment='#')[1])
    return per.IID.map(lambda i:any(x in s for x in w2s.get(i,[])))
for nm,f in [('inADSP_NHW_test',R+'data/groups/adsp_NHW_test.keep'),('inADSP_NHW_ADtrain',R+'data/anc/adspNHW_ad_disj.keep'),('inADSP_NHW_cogtrain',R+'data/anc/adspNHW_cog_disj.keep'),('inADSP_union',R+'data/groups/union.keep')]:
    per[nm]=inset(f)
per['age_ok']=((per.AD==1)&(per.Age>=60))|((per.AD==0)&(per.Age>=65))
per['Age']=np.where(per.Age>90,91,per.Age)
per['Female']=per.sex
def summ(d,lab):
    P(f'{lab:55} N={len(d):5}  cases={int((d.AD==1).sum()):4}  controls={int((d.AD==0).sum()):5}')
P('\n== Funnel ==')
for e,en in [(1,'White'),(2,'Black'),(3,'Hispanic')]:
    d=per[per.ethn==e]
    P(f'--- {en} ---')
    summ(d,'all people')
    d=d[d.AD.notna()]; summ(d,'with AD case/control status')
    d=d[d.age_ok]; summ(d,'+ age rule (cases>=60, controls>=65)')
    summ(d[d.adspWGS],'  of which have ADSP WGS (mapping)')
    a=d[d.array]; summ(a,'+ has imputed array genotype (mega_merge)')
    summ(a[a.adspWGS],'  array AND ADSP WGS')
    summ(a[a.inADSP_union],'  array AND in our ADSP sets (union.keep)')
    if e==1:
        for nm in ['inADSP_NHW_test','inADSP_NHW_ADtrain','inADSP_NHW_cogtrain']: summ(d[d[nm]],f'  (pheno-ok) in {nm}')
        P('  Age cases mean/min/max:',a[a.AD==1].Age.describe()[['mean','min','max']].round(1).to_dict(),' controls:',a[a.AD==0].Age.describe()[['mean','min','max']].round(1).to_dict())
        P('  Female frac:',round(a.Female.mean(),3),' lastCDR controls:',a[a.AD==0].lastCDR.value_counts().to_dict())
per.to_csv(O+'whicap_person_pheno.tsv',sep='\t',index=False)
w=per[(per.ethn==1)&per.AD.notna()&per.age_ok&per.array][['IID','AD','Age','Female','adspWGS','inADSP_union']]
w.to_csv(O+'whicap_NHW_candidate.tsv',sep='\t',index=False)
P('\nwrote whicap_person_pheno.tsv, whicap_NHW_candidate.tsv', len(w))
L.close()
