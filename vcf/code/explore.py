import os
import pandas as pd, numpy as np
df = pd.read_csv(os.environ.get('SEQC2_VCF_WORK','work')+'/calls.csv.gz', low_memory=False)
df['key']=df.chrom+':'+df.pos.astype(str)+':'+df.ref+'>'+df.alt
p=df[df.pas]
nlib = df.groupby(['assay','sample','ng']).apply(lambda g: g[['site','rep']].drop_duplicates().shape[0])
print(nlib.to_string())
for a in ['BRP','IDT','ROC','TFS']:
    D = p[(p.assay==a)&p['sample'].str.startswith('D')]
    n = nlib[(a, D['sample'].iloc[0], 25)]
    g = D.groupby('key').agg(n=('vaf','size'), v=('vaf','median'))
    g['frac']=g.n/n
    print(a, 'D libs',n, 'keys',len(g))
    print(pd.crosstab(pd.cut(g.v,[0,.002,.005,.01,.02,.05,.1,.25,.35,.65,.9,1.01]), pd.cut(g.frac,[0,.25,.5,.75,.99,1.0])).to_string())
