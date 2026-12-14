import os
# map ROC hg38 -> hg19 by matching germline (B) variants with BRP/IDT
import pandas as pd, numpy as np
df = pd.read_csv(os.environ.get('SEQC2_VCF_WORK','work')+'/calls.csv.gz', low_memory=False)
g = df[(df.vaf>0.3)&df.pas]
hg19 = g[g.assay.isin(['BRP','IDT','TFS'])][['chrom','pos','ref','alt']].drop_duplicates()
roc = g[g.assay=='ROC'][['chrom','pos','ref','alt']].drop_duplicates()
anchors=[]
for c, r in roc.groupby('chrom'):
    h = hg19[hg19.chrom==c]
    for _,x in r.iterrows():
        m = h[(h.ref==x.ref)&(h.alt==x.alt)]
        if len(m)==0: continue
        d = x.pos - m.pos.values
        anchors += [(c, x.pos, dd) for dd in d]
a = pd.DataFrame(anchors, columns=['chrom','pos38','off'])
# for each roc anchor choose offset that's consistent with neighbours: mode within chrom window 5Mb
a['win']=a.pos38//5_000_000
best = a.groupby(['chrom','win']).off.agg(lambda s: s.value_counts().index[0]).rename('off').reset_index()
cnt = a.merge(best,on=['chrom','win','off']).groupby(['chrom','win']).size().rename('n').reset_index()
best=best.merge(cnt); print(best.to_string())
best.to_csv(os.environ.get('SEQC2_VCF_WORK','work')+'/roc_offsets.csv', index=False)
