#!/usr/bin/env python3
# Chapter 14: neuropathology and AD-biomarker outcomes in the existing test sets (people who already have PRS scores), used in place
# of the clinical AD diagnosis. Read-only on sources; writes c7/np/pheno/<test>__<outcome>.tsv (IID, Y, Age, Female) + c7/np/outcomes.tsv.
#   ADSP NHW / NHB Set B : Braak stage (0-6; ADSP case/control phenotype file), autopsied people, age >= 60 (test-file age; 90+ = 91)
#   FHS Set B             : brain-bank neuropathology (t_autbrd): Braak, CERAD neuritic plaques, CAA, arteriolosclerosis; age >= 60
#   ADNI NHW              : baseline AV45 amyloid PET SUVR, FDG PET, hippocampal volume / ICV (ADNIMERGE), CSF Abeta42, p-tau181,
#                           t-tau (UPenn, MEDIAN batch); age at the baseline visit >= 60. ADNI NHB / Hispanic / Asian: too few people.
#   GAPP Peru             : plasma p-tau217 (log), p-tau231, p-tau217 / Abeta42 ratio; age >= 60
# Binary versions (classification): Braak V-VI vs 0-IV, CERAD moderate/frequent vs none/sparse, amyloid PET positive (SUVR >= 1.11),
# CSF Abeta42 positive (< 192 pg/ml). An outcome is kept if N >= 50 (binary: >= 15 in each class).
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, '/path/to/project/scripts'); from c7cfg import TESTS, C
G = '/path/to/lab/'; O = C + 'np/pheno/'; os.makedirs(O, exist_ok=True); S = C + 'np/adni_src/'
LOG = open(C + 'np/np_pheno_log.txt', 'w')
def P(*a):
    s = ' '.join(map(str, a)); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
num = lambda s: pd.to_numeric(pd.Series(s).astype(str).str.replace('>', '').str.replace('<', '').str.strip(), errors='coerce').values
fam = lambda t: set(pd.read_csv(TESTS[t]['bed'] + '.fam', sep=r'\s+', header=None, usecols=[1], dtype=str)[1])
rows = []
def save(test, oc, label, kind, d, source):
    d = d.dropna(subset=['Y', 'Age']).copy(); d['Age'] = np.where(d.Age > 90, 91, d.Age); d = d[d.Age >= 60].drop_duplicates('IID')
    n = len(d); ok = n >= 50
    if kind == 'bin': n1 = int((d.Y == 1).sum()); n0 = int((d.Y == 0).sum()); ok = ok and min(n1, n0) >= 15
    else: n1 = n0 = None
    r = dict(test=test, outcome=oc, label=label, kind=kind, N=n, n1=n1, n0=n0, mean=float(d.Y.mean()) if n else np.nan, sd=float(d.Y.std()) if n else np.nan,
             age_mean=float(d.Age.mean()) if n else np.nan, female_pct=float(100 * d.Female.mean()) if n else np.nan, used=ok, source=source)
    rows.append(r); P(r)
    if ok: d[['IID', 'Y', 'Age', 'Female']].to_csv(O + f'{test}__{oc}.tsv', sep='\t', index=False)
# ---------------- ADSP Braak
a = pd.read_csv(G + 'data/ADSP/adsp_R5_cc_phenotypes.FIXED.csv', dtype=str)[['SampleID', 'Braak']]
for t in ['adspNHW', 'adspNHB', 'adspNHA', 'adspCH', 'adspHB']:
    tp = pd.read_csv(TESTS[t]['pheno'], sep='\t', dtype={'IID': str})
    d = tp[['IID', 'Age', 'Female']].merge(a.rename(columns={'SampleID': 'IID'}), on='IID'); d['Age'] = num(d.Age); d['Female'] = num(d.Female); b = num(d.Braak)
    save(t, 'braak', 'Braak stage (0-6)', 'cont', d.assign(Y=b), 'ADSP case/control phenotypes, Braak')
    save(t, 'braak56', 'Braak V-VI vs 0-IV', 'bin', d.assign(Y=np.where(np.isnan(b), np.nan, (b >= 5).astype(float))), 'ADSP case/control phenotypes, Braak')
# ---------------- FHS brain bank
fh = pd.read_csv(G + 'NotBackedUp/New_QC_user/Framingham/Pheno/phs000007.v34.pht002075.v5.p15.c1.t_autbrd_2022_a_1472s.HMB-IRB-MDS.txt', sep='\t', comment='#', dtype=str)
tp = pd.read_csv(TESTS['fhsNHW']['pheno'], sep='\t', dtype={'IID': str})
d = tp[['IID', 'Age', 'Female']].merge(fh.rename(columns={'shareid': 'IID'}), on='IID'); d['Age'] = num(d.Age); d['Female'] = num(d.Female)
P('FHS Set B with brain-bank record', len(d))
def fv(c, lo=0, hi=9):
    v = num(d[c]); return np.where((v >= lo) & (v <= hi), v, np.nan)
b = fv('npbraak', 0, 6); ce = fv('npneur', 0, 3); caa = fv('npamy', 0, 3); art = fv('nparter', 0, 3)
src = 'FHS brain bank (dbGaP pht002075, t_autbrd)'
save('fhsNHW', 'braak', 'Braak stage (0-6)', 'cont', d.assign(Y=b), src)
save('fhsNHW', 'braak56', 'Braak V-VI vs 0-IV', 'bin', d.assign(Y=np.where(np.isnan(b), np.nan, (b >= 5).astype(float))), src)
save('fhsNHW', 'cerad', 'CERAD neuritic plaques (0-3)', 'cont', d.assign(Y=ce), src)
save('fhsNHW', 'cerad23', 'CERAD moderate/frequent vs none/sparse', 'bin', d.assign(Y=np.where(np.isnan(ce), np.nan, (ce >= 2).astype(float))), src)
save('fhsNHW', 'caa', 'Cerebral amyloid angiopathy (0-3)', 'cont', d.assign(Y=caa), src)
save('fhsNHW', 'arter', 'Arteriolosclerosis (0-3)', 'cont', d.assign(Y=art), src)
# ---------------- ADNI biomarkers (baseline)
m = pd.read_csv(S + 'adnimerge.csv', dtype=str, low_memory=False); bl = m[m.VISCODE == 'bl'].copy()
bl['Age'] = num(bl.AGE); bl['hippo'] = 1000 * num(bl['Hippocampus.bl']) / num(bl['ICV.bl'])
u = pd.read_csv(S + 'upennbiomk_master.csv', dtype=str); u = u[(u.BATCH == 'MEDIAN') & (u.VISCODE == 'bl')].drop_duplicates('RID')
bl = bl.merge(u[['RID', 'ABETA', 'TAU', 'PTAU']], on='RID', how='left')
for t in ['adniNHW', 'adniNHB', 'adniHispanic', 'adniAsian']:
    tp = pd.read_csv(TESTS[t]['pheno'], sep='\t', dtype={'IID': str})[['IID', 'Female']]
    d = tp.merge(bl.rename(columns={'PTID': 'IID'}), on='IID'); d['Female'] = num(d.Female)
    av = num(d['AV45.bl']); ab = num(d.ABETA)
    src = 'ADNIMERGE package (baseline visit); CSF: UPenn MEDIAN batch'
    save(t, 'av45', 'Amyloid PET, AV45 SUVR', 'cont', d.assign(Y=av), src)
    save(t, 'av45pos', 'Amyloid PET positive (SUVR >= 1.11)', 'bin', d.assign(Y=np.where(np.isnan(av), np.nan, (av >= 1.11).astype(float))), src)
    save(t, 'fdg', 'FDG PET (ADNI meta-ROI)', 'cont', d.assign(Y=num(d['FDG.bl'])), src)
    save(t, 'hippo', 'Hippocampal volume / ICV (x1000)', 'cont', d.assign(Y=d.hippo.values), src)
    save(t, 'csfab', 'CSF Abeta42 (pg/ml)', 'cont', d.assign(Y=ab), src)
    save(t, 'csfabpos', 'CSF Abeta42 positive (< 192 pg/ml)', 'bin', d.assign(Y=np.where(np.isnan(ab), np.nan, (ab < 192).astype(float))), src)
    save(t, 'csfptau', 'CSF p-tau181 (pg/ml)', 'cont', d.assign(Y=num(d.PTAU)), src)
    save(t, 'csfttau', 'CSF t-tau (pg/ml)', 'cont', d.assign(Y=num(d.TAU)), src)
# ---------------- GAPP plasma p-tau
g = pd.read_csv(G + 'shared/collaborator/ptau_plama_work/data/merged_GAPP_ptau217_231_final.txt', sep='\t', dtype=str)
g = g.loc[:, ~g.columns.duplicated()]
gf = pd.DataFrame({'IID': sorted(fam('gapp'))}); gf['key'] = gf.IID.str.split('_').str[-1]
d = gf.merge(g.rename(columns={'IID': 'key'}), on='key'); d['Age'] = num(d.AGE)
tp = pd.read_csv(TESTS['gapp']['pheno'], sep='\t', dtype={'IID': str})[['IID', 'Female']]
d = d.merge(tp, on='IID', how='left'); d['Female'] = num(d.Female); P('GAPP test people with plasma p-tau', len(d))
src = 'GAPP plasma p-tau (merged_GAPP_ptau217_231_final)'
save('gapp', 'ptau217', 'Plasma p-tau217 (log)', 'cont', d.assign(Y=num(d.LOGpt217fg)), src)
save('gapp', 'ptau231', 'Plasma p-tau231', 'cont', d.assign(Y=num(d.pTau231)), src)
save('gapp', 'pt217ab42', 'Plasma p-tau217 / Abeta42 ratio', 'cont', d.assign(Y=num(d.PT217AB42ratio)), src)
pd.DataFrame(rows).to_csv(C + 'np/outcomes.tsv', sep='\t', index=False); P('DONE')
