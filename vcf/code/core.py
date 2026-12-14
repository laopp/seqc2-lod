# shared: load calls, define truth, detection matrix
import os, sys
import pandas as pd, numpy as np
_HERE=os.path.dirname(os.path.abspath(__file__)); _VCF=os.path.dirname(_HERE); _ROOT=os.path.dirname(_VCF)
sys.path.insert(0,_ROOT)
from common.seqc2 import COMP, subst_class as subclass, read_bed, in_bed, load_known_positives, FRAC_A as FRAC
# Paths (override with environment variables)
DATA=os.environ.get('SEQC2_VCF_DATA', os.path.join(_VCF,'data'))+'/'   # raw/, reference/, bed/ unpacked here
W=os.environ.get('SEQC2_VCF_WORK', os.path.join(_VCF,'work'))+'/'      # intermediates (calls.csv.gz, pickles)
REF=DATA+'reference/'; BED=DATA+'bed/'
os.makedirs(W,exist_ok=True)
def load():
    df = pd.read_csv(W+'calls.csv.gz', low_memory=False)
    df['key']=df.chrom+':'+df.pos.astype(str)+':'+df.ref+'>'+df.alt
    df['lib']=df.assay+'|'+df['sample']+'|'+df.site+'|'+df.ng.astype(str)+'|'+df.rep.astype(str)
    df['base']=df['sample'].str[0]          # A(C01) B D E F
    df['IS']=df['sample'].str.endswith('IS')
    df['plasma']=df['sample'].str.contains('p')
    # call definition: IDT lab PASS has a hard 2% VAF floor (f0.02); use relaxed call = PASS or only f0.02
    df['call']=df.pas | ((df.assay=='IDT') & (df.filt=='f0.02'))
    df.loc[df.assay=='IDT','call'] &= df.loc[df.assay=='IDT','vaf']>=0.002
    df.loc[df.assay=='TFS','call'] &= (df.loc[df.assay=='TFS','vaf']>0)&(df.loc[df.assay=='TFS','ad']>0)
    df['vtype']=np.where((df.ref.str.len()==1)&(df.alt.str.len()==1),'SNV',np.where(df.ref.str.len()==df.alt.str.len(),'MNV','indel'))
    return df
def libs(df):
    L = df[['lib','assay','sample','base','site','ng','rep','IS','plasma']].drop_duplicates('lib')
    return L
def spikein(df):
    """Accugenomics IS spike-in variants: recurrent in IS-spiked libs but absent from matched non-IS libs (constant VAF, not diluted)"""
    out={}
    for a,g in df[df.call].groupby('assay'):
        L=df[df.assay==a].groupby('sample').lib.nunique()
        f=g.groupby(['key','sample']).lib.nunique().unstack(fill_value=0)
        f=f.div(L[f.columns],axis=1)
        isc=[c for c in f.columns if c.endswith('IS')]; non=[c for c in f.columns if not c.endswith('IS') and c not in ('AC01',)]
        if not isc: out[a]=set(); continue
        if a=='IDT': sel=(f['BfIS']>=0.5)&(f['Ep']<=0.1)
        else: sel=(f[isc].max(axis=1)>=0.5)&(f[[c for c in non if c[0] in 'BDE']].max(axis=1)<=0.1)
        out[a]=set(f.index[sel])
    return out
_SP=None
def truth(df):
    """per assay: variants recurrent (>=75% libs) in Lbx-high (D) at 0.2%-25% median VAF, absent (VAF>2%) from B."""
    out=[]; SP=spikein(df)
    for a,g in df.groupby('assay'):
        D=g[(g.base=='D')&g.call]; nD=g[g.base=='D'].lib.nunique()
        Bc=g[(g.base=='B')&g.call]; nB=g[g.base=='B'].lib.nunique()
        bfrac=Bc.groupby('key').lib.nunique()/nB
        B=set(g[(g.base=='B')&(g.vaf>0.02)].key)|set(bfrac[bfrac>=0.2].index)|SP.get(a,set())
        s=D.groupby('key').agg(nD=('lib','nunique'), vafD=('vaf','median'), chrom=('chrom','first'), pos=('pos','first'),
                               ref=('ref','first'), alt=('alt','first'), vtype=('vtype','first'))
        s['fracD']=s.nD/nD
        t=s[(s.fracD>=0.75)&(s.vafD>0.002)&(s.vafD<=0.25)&(~s.index.isin(B))].copy()
        t['assay']=a; t['expE']=t.vafD/5; t['expF']=t.vafD/25
        out.append(t.reset_index())
    T=pd.concat(out); T['sub']=[subclass(r,a) for r,a in zip(T.ref,T.alt)]
    return T
def germline(df):
    """sites present in B or at >=25% VAF in D: excluded from FP counting"""
    g = df[((df.base=='B')&(df.vaf>0.02)) | ((df.base=='D')&(df.vaf>0.25))]
    return set(zip(g.assay,g.key))
def detmatrix(df,T,bases=('E','F')):
    L=libs(df); L=L[L.base.isin(bases)]
    m=T.merge(L,on='assay')
    c=df[df.call][['lib','key','vaf','dp','ad']]
    m=m.merge(c,on=['lib','key'],how='left')
    m['det']=m.vaf.notna()
    m['exp']=np.where(m.base=='F',m.expF,m.expE)
    return m

# ================= reference-based truth (Jones et al. 2021, figshare 13511829) =================
PANEL_BED={'BRP':'LBx_BRP_hg19.bed','IDT':'LBx_IDT_hg19.bed','ILM':'LBx_ILM_hg19.bed','ROC':'LBx_ROC_hg38.bed','TFS':'LBx_TFS_pre-defined_Hotspots_hg19.bed'}
def bed_intersect_bp(a,b):
    tot=0
    for c,g in a.groupby('chrom'):
        h=b[b.chrom==c]
        if h.empty: continue
        for s,e in zip(g.start,g.end):
            m=h[(h.start<e)&(h.end>s)]
            tot+=int((np.minimum(m.end,e)-np.maximum(m.start,s)).clip(lower=0).sum())
    return tot
def load_kp(build):
    f=REF+('KnownPositives_hg19.vcf.gz' if build=='hg19' else 'KnownPositives_hg19ToHg38.vcf.gz')
    return load_known_positives(f)
_KN={}
def known_neg(build):
    if build not in _KN: _KN[build]=read_bed(REF+f'KnownNegatives_{build}.bed.gz')
    return _KN[build]
def truth_ref(df):
    """Known positives (Sample A reference) inside each panel's targets; drop sites where Sample B carries a germline allele"""
    out=[]
    for a in ['BRP','IDT','ILM','ROC','TFS']:
        build='hg38' if a=='ROC' else 'hg19'; k=load_kp(build); bed=read_bed(BED+PANEL_BED[a])
        k=k[in_bed(k.chrom.values,k.pos.values,bed,pad=(0 if a!='TFS' else 0))].copy()
        g=df[(df.assay==a)&(df.base=='B')&(df.vaf>0.2)]
        bpos=set(zip(g.chrom,g.pos))
        k=k[[ (c,p) not in bpos for c,p in zip(k.chrom,k.pos)]]
        k['assay']=a; k['vafD']=k.vafA*FRAC['D']; k['expE']=k.vafA*FRAC['E']; k['expF']=k.vafA*FRAC['F']
        k['vtype']=np.where((k.ref.str.len()==1)&(k.alt.str.len()==1),'SNV',np.where(k.ref.str.len()==k.alt.str.len(),'MNV','indel'))
        out.append(k)
    T=pd.concat(out); T['sub']=[subclass(r,a) for r,a in zip(T.ref,T.alt)]
    return T
def kn_flag(df):
    """True where a call sits at a Known Negative position (per build)"""
    res=np.zeros(len(df),bool)
    for build,m in [('hg38',df.assay=='ROC'),('hg19',df.assay!='ROC')]:
        idx=np.where(m)[0]; res[idx]=in_bed(df.chrom.values[idx],df.pos.values[idx],known_neg(build))
    return res
def kn_panel_bp():
    out={}
    for a,f in PANEL_BED.items():
        out[a]=bed_intersect_bp(read_bed(BED+f),known_neg('hg38' if a=='ROC' else 'hg19'))
    return out
