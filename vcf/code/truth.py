import os
import pandas as pd, numpy as np, sys
df = pd.read_csv(sys.argv[1])
beds = {'BRP':'bed/LBx_BRP_hg19.bed','IDT':'bed/LBx_IDT_hg19.bed','ROC':'bed/LBx_ROC_hg38.bed','TFS':'bed/LBx_TFS_pre-defined_Hotspots_hg19.bed'}
def load_bed(p):
    b = pd.read_csv(os.environ.get('SEQC2_VCF_DATA','data')+'/'+p, sep='\t', header=None, usecols=[0,1,2], comment='t')
    b.columns=['chrom','s','e']; b=b.sort_values(['chrom','s'])
    # merge
    out=[]
    for c,g in b.groupby('chrom'):
        cs,ce=None,None
        for s,e in zip(g.s,g.e):
            if cs is None: cs,ce=s,e
            elif s<=ce: ce=max(ce,e)
            else: out.append((c,cs,ce)); cs,ce=s,e
        out.append((c,cs,ce))
    return pd.DataFrame(out,columns=['chrom','s','e'])
def ontarget(d, bed, pad=0):
    res = np.zeros(len(d), bool)
    for c,g in bed.groupby('chrom'):
        idx = np.where(d.chrom.values==c)[0]
        if len(idx)==0: continue
        p = d.pos.values[idx]
        s=g.s.values-pad; e=g.e.values+pad
        k = np.searchsorted(s, p-1, side='right')-1  # BED 0-based: pos-1 in [s,e)
        ok = (k>=0) & (p-1 < e[np.clip(k,0,None)])
        res[idx]=ok
    return res
for a,p in beds.items():
    bed=load_bed(p); m=df.assay==a
    print(a, 'bed kb', round((bed.e-bed.s).sum()/1000,1), 'ontarget frac', ontarget(df[m],bed).mean().round(3))
