# c7_megaprsa.py (2026-11-21, tool audit fix 1): copy of c7_megaprs.py with the APOE region KEPT (same LD correlations, heritability
# model and pseudo cross-validation); outputs prs/c7/megaprsa_w/. BLD-LDAK not used (its annotations are hg19 and would need a liftover).
# Copy of 86_megaprs.py for the ancestry-matched runs (outputs under prs/c7/; the original script is unchanged).
#!/usr/bin/env python3
# MegaPRS (Zhang, Prive, Vilhjalmsson, Speed 2021; LDAK 7.01). Usage: 86_megaprs.py cors ANC | fit NAME
#  cors: predictor-predictor correlations from the ancestry-matched LD reference (ldref merged; eur = ADSP NHW 5k, amr = U19,
#        eas = ADSP Asian) with Berisa break-points lifted to GRCh38 (LDAK --calc-cors --break-points), per chromosome then joined.
#  fit : --mega-prs with default BayesR prior and the one-parameter LDAK heritability model; hyper-parameters chosen by LDAK's
#        pseudo cross-validation of the summary statistics. Summary file = Predictor A1 A2 n Z (APOE region removed).
import sys, os, subprocess, pandas as pd
R='/path/to/project/'; LD=R+'tools/ldak/ldak7.01.linux'; W0=R+'prs/megaprs_work/'
os.makedirs(W0,exist_ok=True)
def run(c,log):
    r=subprocess.run(c,shell=True,capture_output=True,text=True); open(log,'a').write(c+'\n'+r.stdout[-20000:]+r.stderr[-5000:])
    if r.returncode: raise RuntimeError(c+r.stdout[-2000:]+r.stderr[-2000:])
mode,arg=sys.argv[1],sys.argv[2]
if mode=='cors':
    anc=arg; bp=R+'ref/blocks/berisa_hg38.ldak.txt'
    if not os.path.exists(bp):
        b=pd.read_csv(R+'ref/blocks/berisa_eur_hg38.tsv',sep='\t'); rows=[]
        for c,g in b.groupby('chr'): rows+= [(c,x) for x in sorted(set(g.start)|set(g.end))]
        pd.DataFrame(rows,columns=['Chromosome','Basepair']).to_csv(bp,sep=' ',index=False)
    ref=R+f'tools/sbrc/ref_{anc}/all_id'; lst=W0+f'cors_{anc}.list'; L=[]
    for c in range(1,23):
        o=W0+f'cors_{anc}_chr{c}'; L.append(o)
        if not os.path.exists(o+'.cors.bin'): run(f'{LD} --calc-cors {o} --bfile {ref} --break-points {bp} --chr {c} --max-threads 16',W0+f'cors_{anc}.log')
    open(lst,'w').write('\n'.join(L)+'\n'); run(f'{LD} --join-cors {W0}cors_{anc} --corslist {lst}',W0+f'cors_{anc}.log'); print('CORS DONE',anc)
else:
    nm=arg; anc=sys.argv[3]; W=R+'prs/c7/megaprsa_work/'+nm+'/'; os.makedirs(W,exist_ok=True)
    s=pd.read_csv(R+f'prs/c7/sst/{nm}.tsv',sep='\t',dtype={'ID':str})
    # v2 (2026-11-21): APOE region KEPT
    pd.DataFrame({'Predictor':s.ID,'A1':s.a1,'A2':s.a0,'n':s.n_eff.round().astype(int),'Z':s.beta/s.beta_se}).to_csv(W+'sumstats.txt',sep=' ',index=False)
    run(f'{LD} --mega-prs {W}mega --summary {W}sumstats.txt --cors {W0}cors_{anc} --allow-ambiguous YES --max-threads 16',W+'ldak.log')
    e=pd.read_csv(W+'mega.effects',sep=r'\s+',dtype=str); cols=e.columns.tolist()
    os.makedirs(R+'prs/c7/megaprsa_w',exist_ok=True)
    pd.DataFrame({'ID':e[cols[0]],'A1':e[cols[1]],'SCORE':e[cols[4]].astype(float)}).to_csv(R+f'prs/c7/megaprsa_w/{nm}.weights.tsv',sep='\t',index=False)
    print('DONE',nm,anc,len(e),cols)
