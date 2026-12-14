import os, sys, json; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *; from plotstyle import *
import statsmodels.api as sm
from statsmodels.stats.proportion import proportion_confint
df=load(); T=pd.read_csv(W+'truth_ref.csv'); M=detmatrix(df,T)
R={}
A=['BRP','IDT','ILM','ROC','TFS']
M['cond']=M['sample']+'_'+M.ng.astype(str)+'ng'
# ---------- 1a sensitivity vs expected VAF (Ef 25ng or EfIS 25ng IDT)
prim={'BRP':'Ef_25ng','IDT':'EfIS_25ng','ILM':'Ef_25ng','ROC':'Ef_25ng','TFS':'Ef_25ng'}
bins=[0,0.001,0.002,0.005,0.01,0.025,1]; lab=['<0.1%','0.1-0.2%','0.2-0.5%','0.5-1%','1-2.5%','>2.5%']
M['bin']=pd.cut(M.exp,bins,labels=lab)
fig,ax=plt.subplots(figsize=(7,4))
sens={}
for a in A:
    g=M[(M.assay==a)&(M.cond==prim[a])]
    s=g.groupby('bin',observed=False).det.agg(['sum','count'])
    s=s[s['count']>=8]
    lo,hi=proportion_confint(s['sum'],s['count'],method='wilson')
    x=[lab.index(i) for i in s.index]
    ax.errorbar(x,s['sum']/s['count'],yerr=[np.clip(s['sum']/s['count']-lo,0,None),np.clip(hi-s['sum']/s['count'],0,None)],marker='o',color=COL[a],label=a,capsize=2,lw=1.5)
    sens[a]={k:[int(r['sum']),int(r['count'])] for k,r in s.iterrows()}
    sens[a]['overall']=round(g.det.mean(),3)
ax.set_xticks(range(len(lab))); ax.set_xticklabels(lab); ax.set_ylim(0,1.05)
ax.set_xlabel('Expected VAF in Lbx-low (Sample E, 25 ng)'); ax.set_ylabel('Sensitivity (per variant-replicate)')
ax.legend(ncol=4,loc='lower right'); ax.set_title('Sensitivity vs expected VAF',loc='left')
fig.savefig(FIG+'01_sensitivity_vs_vaf.png'); R['sens_bins']=sens
# ---------- 1b+1c LoD95 per assay x condition (logistic on log10 VAF, bootstrap by variant)
def fit(g, link='logit'):
    X=sm.add_constant(np.log10(g.exp.values)); fam=sm.families.Binomial(sm.families.links.Logit() if link=='logit' else sm.families.links.Probit())
    r=sm.GLM(g.det.astype(float).values,X,family=fam).fit()
    b0,b1=r.params
    q=np.log(0.95/0.05) if link=='logit' else 1.6448536
    return 10**((q-b0)/b1), r
rng=np.random.default_rng(1); lod=[]
for (a,c),g in M[M.base=='E'].groupby(['assay','cond']):
    if a=='TFS' or g.det.mean()<0.05: continue
    l,r=fit(g); lp,_=fit(g,'probit')
    keys=g.key.unique(); bs=[]
    gi=g.set_index('key')
    for _ in range(300):
        kk=rng.choice(keys,len(keys)); gb=gi.loc[kk].reset_index()
        try: bs.append(fit(gb)[0])
        except Exception: pass
    lod.append(dict(assay=a,cond=c,n_var=len(keys),n_obs=len(g),sens=round(g.det.mean(),3),LoD95_logit=l,lo=np.percentile(bs,2.5),hi=np.percentile(bs,97.5),LoD95_probit=lp,slope=r.params[1],aic=r.aic))
lod=pd.DataFrame(lod); print(lod.round(5).to_string()); lod.to_csv(W+'lod95.csv',index=False); R['lod']=lod.round(6).to_dict('records')
fig,axs=plt.subplots(1,4,figsize=(15,3.8),sharey=True)
xs=np.logspace(-4,-1.3,200)
for ax,a in zip(axs,['BRP','IDT','ILM','ROC']):
    conds=sorted(M[(M.assay==a)&(M.base=='E')].cond.unique())
    for i,c in enumerate(conds):
        g=M[(M.assay==a)&(M.cond==c)]
        l,r=fit(g); p=r.predict(sm.add_constant(np.log10(xs)))
        ax.plot(xs*100,p,color=EXTRA[i],label=c.replace('_',' '))
        s=g.groupby(pd.qcut(np.log10(g.exp),6),observed=True).agg(x=('exp','median'),y=('det','mean'))
        ax.plot(s.x*100,s.y,'o',color=EXTRA[i],ms=5,alpha=.8)
    ax.axhline(0.95,color='#666666',lw=1,ls='--'); ax.set_xscale('log'); ax.set_title(a,loc='left'); ax.set_xlabel('Expected VAF (%)')
    ax.legend(fontsize=8,loc='upper left')
axs[0].set_ylabel('P(detect)'); fig.suptitle('Detection-probability curves by DNA input / matrix (dashed = 95%)',x=0.01,ha='left',y=1.06)
fig.savefig(FIG+'02_lod_curves_input.png')
# ---------- 1d VAF accuracy (observed E vs expected)
acc=[]
fig,axs=plt.subplots(1,5,figsize=(16,3.4))
for ax,a in zip(axs,A):
    g=M[(M.assay==a)&(M.cond==prim[a])&M.det]
    v=g.groupby('key').agg(obs=('vaf','median'),exp=('exp','first'))
    lr=np.polyfit(np.log10(v.exp),np.log10(v.obs),1)
    bias=np.median(v.obs/v.exp)
    acc.append(dict(assay=a,n=len(v),slope_loglog=lr[0],median_ratio_obs_exp=bias,spearman=v.corr('spearman').iloc[0,1]))
    ax.loglog(v.exp*100,v.obs*100,'o',color=COL[a],ms=4,alpha=.7); lim=[0.03,10]; ax.plot(lim,lim,color='#666666',lw=1)
    ax.set_title(f'{a}  obs/exp={bias:.2f}',loc='left'); ax.set_xlabel('Expected VAF (%)')
axs[0].set_ylabel('Observed median VAF (%) when detected')
fig.savefig(FIG+'04_vaf_accuracy.png'); R['vaf_acc']=pd.DataFrame(acc).round(3).to_dict('records'); print(pd.DataFrame(acc).round(3))
# ---------- 1e specificity: FP in pure background B and in E
G=germline(df); Tk=set(zip(T.assay,T.key))
bedkb={k:v/1000 for k,v in kn_panel_bp().items()}; print('known-negative on-target kb',bedkb)
c=df[df.call & df.base.isin(['B','E']) & (df['sample']!='AC01')].copy()
c['germ']=[(a,k) in G for a,k in zip(c.assay,c.key)]; c['tru']=[(a,k) in Tk for a,k in zip(c.assay,c.key)]
Dany=set(zip(df[(df.base=='D')&df.call].assay,df[(df.base=='D')&df.call].key))
c['inD']=[(a,k) in Dany for a,k in zip(c.assay,c.key)]
import pickle; SP=pickle.load(open(W+'spikein.pkl','rb'))
# probable IS spike-ins: called in >=2 IS-spiked libs of an assay and never in that assay's non-IS libs
isk=set()
for a,g in df[df.call].groupby('assay'):
    k_is=g[g.IS].groupby('key').lib.nunique(); k_non=set(g[~g.IS].key)
    isk|={(a,k) for k in k_is[k_is>=2].index if k not in k_non}
    isk|={(a,k) for k in SP.get(a,())}
    # synthetic internal-standard MNVs recurrent in background libraries (e.g. IDT carries them in every sample)
    nB=df[(df.assay==a)&(df.base=='B')].lib.nunique()
    bm=g[(g.base=='B')&(g.vtype=='MNV')].groupby('key').lib.nunique()
    isk|={(a,k) for k in bm[bm>=0.5*nB].index}
c['spike']=[(a,k) in isk for a,k in zip(c.assay,c.key)]
c['kn']=kn_flag(c)
bgerm=set(zip(df[(df.base=='B')&(df.vaf>0.2)].assay,df[(df.base=='B')&(df.vaf>0.2)].chrom+':'+df[(df.base=='B')&(df.vaf>0.2)].pos.astype(str)))
c['bgerm']=[(a,ch+':'+str(p)) in bgerm for a,ch,p in zip(c.assay,c.chrom,c.pos)]
c['FP']=c.kn&(~c.tru)&(~c.spike)&(~c.bgerm)&(c.vaf<0.25)
c.to_csv(W+'calls_BE_labeled.csv.gz',index=False)
nl=libs(df); nl=nl[nl.base.isin(['B','E'])&(nl['sample']!='AC01')]
fp=c[c.FP].groupby(['assay','sample','ng']).size().rename('FP')
tp=c[c.tru].groupby(['assay','sample','ng']).size().rename('TP')
nlib=nl.groupby(['assay','sample','ng']).size().rename('libs')
spec=pd.concat([fp,tp,nlib],axis=1).fillna(0)
spec['FP_per_lib']=spec.FP/spec.libs; spec['FP_per_Mb']=spec.FP_per_lib/[bedkb[a]/1000 for a in spec.index.get_level_values(0)]
spec['PPV']=spec.TP/(spec.TP+spec.FP)
print(spec.round(3).to_string()); R['spec']=spec.reset_index().round(4).to_dict('records'); spec.to_csv(W+'specificity.csv')
# ---------- 1f repeatability / reproducibility: pairwise detection concordance among truth variants (Ef 25)
rr=[]
for a in A:
    g=M[(M.assay==a)&(M.cond==prim[a])]
    P=g.pivot_table(index='key',columns=['site','rep'],values='det',aggfunc='first').astype(float)
    cols=list(P.columns)
    for i in range(len(cols)):
        for j in range(i+1,len(cols)):
            x,y=P[cols[i]],P[cols[j]]; u=((x+y)>0).sum(); inter=((x+y)==2).sum()
            rr.append(dict(assay=a,kind='within-site' if cols[i][0]==cols[j][0] else 'between-site',jacc=inter/u if u else np.nan,
                           cv=np.nan))
rr=pd.DataFrame(rr); rep=rr.groupby(['assay','kind']).jacc.agg(['mean','count']).round(3); print(rep)
# VAF CV among replicates (detected in >=3 libs)
cvs=[]
for a in A:
    g=M[(M.assay==a)&(M.cond==prim[a])&M.det]
    w=g.groupby(['key','site']).vaf.agg(['mean','std','count']); w=w[w['count']>=3]; cvw=(w['std']/w['mean']).median()
    b=g.groupby('key').vaf.agg(['mean','std','count']); b=b[b['count']>=6]; cvb=(b['std']/b['mean']).median()
    cvs.append(dict(assay=a,cv_within_site=cvw,cv_all_sites=cvb))
cvs=pd.DataFrame(cvs).round(3); print(cvs)
R['repro']=rep.reset_index().to_dict('records'); R['cv']=cvs.to_dict('records')
fig,ax=plt.subplots(figsize=(7.5,3.6))
for i,a in enumerate(A):
    for k,dx in [('within-site',-0.15),('between-site',0.15)]:
        v=rr[(rr.assay==a)&(rr.kind==k)].jacc
        ax.scatter(np.full(len(v),i+dx)+rng.normal(0,0.03,len(v)),v,s=10,color=COL[a],alpha=.5 if k=='between-site' else .9,marker='o' if k=='within-site' else 's')
ax.set_xticks(range(len(A))); ax.set_xticklabels([f'{a}\nwithin | between' for a in A]); ax.set_ylabel('Jaccard of detected truth variants')
ax.set_title('Repeatability (within site) vs reproducibility (between sites), Lbx-low 25 ng',loc='left',fontsize=9)
fig.savefig(FIG+'05_repeatability.png')
# ---------- 1g variant type
vt=M[M.base=='E'].assign(sub=lambda d: d.key.map(T.drop_duplicates('key').set_index('key')['sub']))
vt2=vt[vt.cond.isin(prim.values())].groupby(['assay','vtype']).agg(sens=('det','mean'),n=('key','nunique'),expmed=('exp','median')).round(4)
print(vt2); R['vtype']=vt2.reset_index().to_dict('records')
# logistic adjusting for VAF: indel effect
import statsmodels.formula.api as smf
d=vt[vt.cond.isin(prim.values())&vt.assay.isin(['BRP','IDT','ILM'])].copy(); d['lv']=np.log10(d.exp); d['y']=d.det.astype(int)
r=smf.glm('y ~ lv + C(assay) + C(vtype)',d,family=sm.families.Binomial()).fit(); print(r.summary().tables[1]); R['indel_glm']=str(r.summary().tables[1])
json.dump(R,open(W+'s1.json','w'),default=str,indent=1)
