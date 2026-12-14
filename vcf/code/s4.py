import os, sys, json, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *; from plotstyle import *
from scipy.stats import binom, poisson
rng=np.random.default_rng(7); R={}
# ---------- empirical background (panel of normals) from Illumina Sample B libraries (all candidate records incl. sub-threshold)
b=pd.read_csv(W+'ilm_allrecords.csv.gz'); b=b[b['sample']=='Bf']
b['lib']=b.site+'_'+b.rep.astype(str)
germ=b[b.vaf>0.2][['chrom','pos']].drop_duplicates().assign(g=1)
b=b.merge(germ,on=['chrom','pos'],how='left'); b=b[b.g.isna()&(b.ref.str.len()==1)&(b.alt.str.len()==1)]
libdp=b.groupby('lib').dp.median()
NPOS=501004; NALLELE=NPOS*3
e=b.groupby(['chrom','pos','alt']).agg(altc=('ad','sum'),dp=('dp','sum'),nl=('lib','nunique')).reset_index()
e['dp']=e.dp+(12-e.nl)*libdp.median()
tot_dp=12*libdp.median()
eps_rec=(e.altc+0.5)/(e.dp+1)
n0=NALLELE-len(e); eps0=0.5/(tot_dp+1)
eps_all=np.concatenate([eps_rec.values,np.full(n0,eps0)])
R['pon']=dict(libs=12,lib_median_depth=float(libdp.median()),alleles=NALLELE,alleles_with_alt_evidence=int(len(e)),
             mean_error=float(eps_all.mean()),median_error=float(np.median(eps_all)),p99_error=float(np.quantile(eps_all,.99)),frac_eps_gt_1e3=float((eps_all>1e-3).mean()))
print(R['pon'])
# ---------- simulation machinery
GE=303
ART=0.0
def draw_sites(n, nsim, scale=1.0, select=None, pool_mult=1):
    """returns true eps (nsim x n). select='pon' -> choose n lowest-PoN-estimate sites from pool of n*pool_mult candidates"""
    k=n*pool_mult
    eps=rng.choice(eps_all,(nsim,k))*scale
    if ART>0:
        msk=rng.random((nsim,k))<ART; eps=np.where(msk,10**rng.uniform(-3,-2,(nsim,k)),eps)
    if select=='pon' and pool_mult>1:
        est=(rng.binomial(PON_N,eps)+0.5)/(PON_N+1)
        idx=np.argsort(est,axis=1)[:,:n]; eps=np.take_along_axis(eps,idx,1)
    return eps
PON_N=6*600   # 6 PoN libraries x ~600 informative molecules per site
TFgrid=np.logspace(-6,-1,70)
def stats(alt,N,eps_hat,eps_bar):
    # per-variant rule: site called if alt>=2; count called sites
    ncall=(alt>=2).sum(1)
    # naive aggregate: total alt vs Poisson(sum N * global mean error)
    naive=poisson.sf(alt.sum(1)-1,(N*eps_bar).sum(1))
    # background-aware LLR with per-site eps_hat
    ll=[]
    for tf in TFgrid:
        p=np.clip(tf/2+eps_hat,1e-12,1); p0=np.clip(eps_hat,1e-12,1)
        ll.append((alt*np.log(p/p0)+(N-alt)*np.log1p(-p)-(N-alt)*np.log1p(-p0)).sum(1))
    llr=np.max(np.vstack(ll),0)
    return ncall,-np.log10(naive+1e-300),llr
def simulate(n, ng, rec=0.10, scale=1.0, tf=0.0, nsim=600, select=None, pool_mult=1):
    eps=draw_sites(n,nsim,scale,select,pool_mult)
    N=rng.poisson(ng*GE*rec,(nsim,n))
    alt=rng.binomial(N,np.clip(tf/2+eps,0,1))
    eps_hat=(rng.binomial(PON_N,eps)+0.5)/(PON_N+1)
    return stats(alt,N,eps_hat,eps_all.mean()*scale)
def lod95(n, ng, rec=0.10, scale=1.0, spec=0.99, select=None, pool_mult=1, tfs=np.logspace(-5.5,-1.5,25)):
    c0,nv0,l0=simulate(n,ng,rec,scale,0,2000,select,pool_mult)
    thr=dict(percall=next(m for m in range(0,n+2) if (c0>=m).mean()<=1-spec),naive=np.quantile(nv0,spec),llr=np.quantile(l0,spec))
    out={}
    sens={k:[] for k in thr}
    for tf in tfs:
        c,nv,l=simulate(n,ng,rec,scale,tf,400,select,pool_mult)
        sens['percall'].append((c>=thr['percall']).mean()); sens['naive'].append((nv>thr['naive']).mean()); sens['llr'].append((l>thr['llr']).mean())
    for k,v in sens.items():
        v=np.array(v); i=np.argmax(v>=0.95) if (v>=0.95).any() else None
        out[k]=float(tfs[i]) if i is not None else np.nan
    return out,sens,tfs
# 4a signature size simulation (25 ng, UMI-like recovery 10%, ILM-derived error)
sizes=[1,2,4,8,16,32,64,128,256]
sig=[]
for n in sizes:
    o,_,_=lod95(n,25); sig.append(dict(n=n,**o)); print('n',n,o)
sig=pd.DataFrame(sig); R['signature_size']=sig.to_dict('records')
# 4b DNA input optimization (n=16 and 64)
inp=[]
for n in [16,64]:
    for ng in [5,10,20,40,80]:
        o,_,_=lod95(n,ng); inp.append(dict(n=n,ng=ng,**o))
inp=pd.DataFrame(inp); print(inp); R['dna_input']=inp.to_dict('records')
# 4c background-aware vs naive across error levels; 4d signature optimization (choose lowest-PoN sites from 4x candidates)
bg=[]
for nm,scale,art in [('Empirical ILM background',1.0,0.0),('Stress: +2% artifact sites (0.1-1%)',1.0,0.02),('Stress, UMI-like (10x lower base error)',0.1,0.02)]:
    ART=art
    for sel,pm in [(None,1),('pon',4)]:
        o,_,_=lod95(32,25,scale=scale,select=sel,pool_mult=pm); bg.append(dict(error=nm,selection='random' if sel is None else 'PoN-optimized (best 32 of 128)',**o))
ART=0.0
bg=pd.DataFrame(bg); print(bg.to_string()); R['background_selection']=bg.to_dict('records')
# 4e recovery (library conversion) sensitivity using assay fits
rc=[]
for nm,r in [('IDT-like 2.8%',0.028),('ILM-like 2.6%',0.026),('BRP-like 7.6%',0.076),('ROC-like 10.5%',0.105),('ideal 50%',0.5)]:
    o,_,_=lod95(32,25,rec=r); rc.append(dict(assay_recovery=nm,rec=r,**o))
rc=pd.DataFrame(rc); print(rc); R['recovery']=rc.to_dict('records')
# ---------- empirical multi-variant aggregation on real call matrices (Lbx-low): sample positive if >=m of n tracked variants called
T=pd.read_csv(W+'truth_ref.csv'); df=load(); M=detmatrix(df,T); M['cond']=M['sample']+'_'+M.ng.astype(str)+'ng'
emp=[]
fpsite={}
Cl=pd.read_csv(W+'calls_BE_labeled.csv.gz',low_memory=False)
bedbp={'BRP':226898,'IDT':111194,'ILM':501004,'ROC':226176}
for a in ['BRP','ILM','ROC','IDT']:
    for cond in sorted(M[(M.assay==a)&(M.base=='E')].cond.unique()):
        g=M[(M.assay==a)&(M.cond==cond)]; P=g.pivot_table(index='lib',columns='key',values='det',aggfunc='first').astype(float).values
        nl=g.lib.nunique(); fpl=Cl[(Cl.assay==a)&Cl.FP&(Cl['sample']+'_'+Cl.ng.astype(str)+'ng'==cond)].shape[0]/nl
        q=fpl/(bedbp[a]*3)   # per site-allele false-call probability
        for n in [1,2,4,8,16,32]:
            if n>P.shape[1]: continue
            hits=np.array([P[i,rng.choice(P.shape[1],n,replace=False)].sum() for i in rng.integers(0,P.shape[0],3000)])
            for m in [1,2]:
                fpr=1-binom.cdf(m-1,n,q)
                emp.append(dict(assay=a,cond=cond,n=n,m=m,sample_sens=(hits>=m).mean(),sample_fpr=fpr))
emp=pd.DataFrame(emp); R['empirical_aggregation']=emp[emp.cond.isin(['Ef_10ng','Ef_25ng','EfIS_25ng'])].round(4).to_dict('records')
print(emp[(emp.m==1)].pivot_table(index=['assay','cond'],columns='n',values='sample_sens').round(3))
# ---------- figures
fig,axs=plt.subplots(1,3,figsize=(15,3.9))
ax=axs[0]
for k,lab,c in [('percall','Per-variant calls (>=2 alt reads, m-of-n)','#f47230'),('naive','Naive pooled test (global error)','#f2a600'),('llr','Background-aware LLR (site-specific PoN)','#257de0')]:
    ax.plot(sig.n,sig[k]*100,'o-',color=c,label=lab)
ax.set_xscale('log',base=2); ax.set_yscale('log'); ax.set_xlabel('Signature size (tracked variants)'); ax.set_ylabel('Sample-level LoD95 (tumor fraction, %)'); ax.legend(fontsize=7.5); ax.set_title('Signature size (25 ng, 10% recovery, 99% spec.)',loc='left',fontsize=9)
ax=axs[1]
for i,n in enumerate([16,64]):
    s=inp[inp.n==n]; ax.plot(s.ng,s.llr*100,'o-',color=EXTRA[i],label=f'n={n}, LLR'); ax.plot(s.ng,s.percall*100,'s--',color=EXTRA[i],lw=1.5,label=f'n={n}, per-variant')
ax.set_xscale('log'); ax.set_xticks([5,10,20,40,80]); ax.set_xticklabels(['5','10','20','40','80']); ax.minorticks_off(); ax.set_yscale('log'); ax.set_xlabel('cfDNA input (ng)'); ax.set_ylabel('LoD95 tumor fraction (%)'); ax.legend(fontsize=7.5); ax.set_title('DNA input optimization',loc='left',fontsize=9)
ax=axs[2]
for i,(nm,g) in enumerate(emp[(emp.m==1)&(emp.cond.isin(['Ef_10ng','Ef_25ng']))&(emp.assay.isin(['BRP','ILM','ROC']))].groupby(['assay','cond'])):
    ax.plot(g.n,g.sample_sens,'o-' if nm[1]=='Ef_25ng' else 'o--',color=COL[nm[0]],label=f'{nm[0]} {nm[1].replace("_"," ")}',lw=2 if nm[1]=='Ef_25ng' else 1.5)
ax.set_xscale('log',base=2); ax.set_xlabel('Tracked variants (median VAF ~0.2%)'); ax.set_ylabel('P(sample detected, >=1 hit)'); ax.legend(fontsize=7.5); ax.set_title('Empirical aggregation on real Lbx-low calls',loc='left',fontsize=9)
fig.savefig(FIG+'14_mrd_simulation.png')
fig,ax=plt.subplots(figsize=(7,3.6))
lab=[f"{r.error}\n{r.selection}" for r in bg.itertuples()]; x=np.arange(len(bg))
for j,(k,c,nm) in enumerate([('percall','#f47230','per-variant'),('naive','#f2a600','naive pooled'),('llr','#257de0','background-aware LLR')]):
    ax.bar(x+(j-1)*.26,bg[k]*100,.24,color=c,label=nm)
ax.set_xticks(x); ax.set_xticklabels(lab,fontsize=7.5); ax.set_yscale('log'); ax.set_ylabel('LoD95 tumor fraction (%)'); ax.legend(fontsize=8); ax.set_title('Background-aware detection and PoN-guided signature selection (n=32, 25 ng)',loc='left',fontsize=9)
fig.savefig(FIG+'15_background_aware.png')
json.dump(R,open(W+'s4.json','w'),default=str,indent=1)
emp.to_csv(W+'empirical_aggregation.csv',index=False)
