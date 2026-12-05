#!/usr/bin/env python3
# LD blocks in GRCh38 for the added methods: Berisa & Pickrell 2016 EUR blocks (1,703; copy shipped with mtPGS) and the
# GCTB 4 cM blocks (ref4cM_v37.pos) lifted from GRCh37 to GRCh38 with pyliftover (UCSC chain). Boundaries that fail to lift
# are dropped (neighbouring blocks merge); blocks are made contiguous and non-overlapping per chromosome.
import pandas as pd, numpy as np, os
from pyliftover import LiftOver
R='/path/to/project/'; O=R+'ref/blocks/'; os.makedirs(O,exist_ok=True)
lo=LiftOver(R+'ref/hg19ToHg38.over.chain.gz')
def lift(c,p):
    r=lo.convert_coordinate(f'chr{c}',int(p))
    return int(r[0][1]) if r and r[0][0]==f'chr{c}' else None
def lifted(df):
    out=[]
    for c,g in df.groupby('chr'):
        b=sorted(set([int(x) for x in g.start]+[int(g.end.max())]))
        L=[lift(c,x) for x in b]; L=[x for x in L if x is not None]
        L=sorted(set(L)); L[0]=1; L[-1]=L[-1]+1_000_000
        for i in range(len(L)-1): out.append((c,L[i],L[i+1]))
    return pd.DataFrame(out,columns=['chr','start','end'])
e=pd.read_csv('/path/to/apps/2404/mtPGS/data/EUR_LD_Block.txt',sep=r'\s+',header=None,names=['chr','start','end'])
e['chr']=e.chr.str.replace('chr','').astype(int)
E=lifted(e); E.to_csv(O+'berisa_eur_hg38.tsv',sep='\t',index=False)
with open(O+'berisa_eur_hg38.mtpgs.txt','w') as f:
    for _,r in E.iterrows(): f.write(f'chr{r.chr} \t {r.start} \t {r.end}\n')
g=pd.read_csv(R+'tools/sbrc/ref4cM_v37.pos',sep=r'\s+'); g=g.rename(columns={'Chrom':'chr','StartBP':'start','EndBP':'end'})
G=lifted(g); G.insert(0,'Block',range(1,len(G)+1)); G.columns=['Block','Chrom','StartBP','EndBP']; G['EndBP']=G.EndBP-1
G.to_csv(O+'ref4cM_hg38.pos',sep=' ',index=False)
print('Berisa EUR blocks',len(e),'->',len(E),'; 4cM blocks',len(g),'->',len(G))
