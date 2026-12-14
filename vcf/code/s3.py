import os, sys, json, pickle, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *; from plotstyle import *
import statsmodels.api as sm, statsmodels.formula.api as smf
from scipy.stats import binom
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score, brier_score_loss
from sklearn.inspection import permutation_importance
df=load(); T=pd.read_csv(W+'truth_ref.csv'); M=detmatrix(df,T)
M['cond']=M['sample']+'_'+M.ng.astype(str)+'ng'
R={}; A4=['BRP','IDT','ILM','ROC']
# site depth from D libs
d=df[(df.base=='D')&df.call].assign(dpu=lambda x: np.where(x.assay=='ROC',x.dp2,x.dp)).groupby(['assay','key']).dpu.median().rename('dpD').reset_index()
M=M.merge(d,on=['assay','key'],how='left')
# ---- 3a detection probability model (pooled)
X=M[M.assay.isin(A4)&(M.base=='E')].copy()
X['lv']=np.log10(X.exp); X['lng']=np.log10(X.ng); X['plasma']=X['sample'].str.contains('p').astype(int); X['IS']=X['sample'].str.endswith('IS').astype(int)
X['ldp']=np.log10(X.dpD/ X.groupby('assay').dpD.transform('median')); X['y']=X.det.astype(int); X['indel']=(X.vtype=='indel').astype(int)
f='y ~ lv*C(assay) + lng + plasma + indel + ldp'
r=smf.glm(f,X.dropna(subset=['ldp']),family=sm.families.Binomial()).fit()
print(r.summary().tables[1]); R['glm']=r.params.round(3).to_dict(); R['glm_p']=r.pvalues.round(5).to_dict()
# grouped CV AUC of GLM
aucs=[]; Xd=X.dropna(subset=['ldp']).reset_index(drop=True)
for tr,te in GroupKFold(5).split(Xd,groups=Xd.key):
    rr=smf.glm(f,Xd.iloc[tr],family=sm.families.Binomial()).fit(); aucs.append(roc_auc_score(Xd.y.iloc[te],rr.predict(Xd.iloc[te])))
R['glm_cv_auc']=float(np.mean(aucs)); print('GLM CV AUC',np.mean(aucs))
# input effect: odds ratio per doubling input
R['OR_per_input_doubling']=float(np.exp(r.params['lng']*np.log10(2)))
# ---- 3b variance components on log2(obs/exp) among detected calls (crossed: variant, site, library)
vc=[]
for a in A4:
    g=M[(M.assay==a)&(M.base=='E')&M.det&(M.ng==25)].copy(); g['y']=np.log2(g.vaf/g.exp); g['one']=1
    md=sm.MixedLM.from_formula('y ~ 1',groups='one',vc_formula={'variant':'0+C(key)','site':'0+C(site)','library':'0+C(lib)'},data=g)
    try:
        fr=md.fit(method='lbfgs'); comp=dict(zip(md.exog_vc.names,fr.vcomp)); comp['residual']=fr.scale
    except Exception as e:
        comp={'err':str(e)}
    tot=sum(v for k,v in comp.items() if k!='err'); vc.append(dict(assay=a,**{k:v/tot for k,v in comp.items() if k!='err'},n=len(g)))
vc=pd.DataFrame(vc).round(3); print(vc); R['varcomp']=vc.to_dict('records')
fig,ax=plt.subplots(figsize=(7,3.2)); left=np.zeros(len(vc)); cols={'variant':'#257de0','site':'#f47230','library':'#00b894','residual':'#c4c4c4'}
for k in ['variant','site','library','residual']:
    ax.barh(range(len(vc)),vc[k],left=left,color=cols[k],label=k,height=.6,edgecolor='white',linewidth=2); left+=vc[k].values
ax.set_yticks(range(len(vc))); ax.set_yticklabels(vc.assay); ax.set_xlabel('Share of variance in log2(observed/expected VAF)'); ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,1.22))
ax.set_xlim(0,1); fig.savefig(FIG+'10_variance_components.png')
# ---- 3c molecular sampling model: P(det)=P(Binom(N, v) >= k); fit N (unique informative molecules) and k by MLE
GE_PER_NG=303
ms=[]
fig,axs=plt.subplots(1,4,figsize=(15,3.6),sharey=True)
for ax,a in zip(axs,A4):
    for i,(c,g) in enumerate(M[(M.assay==a)&(M.base=='E')].groupby('cond')):
        best=None
        for k in range(1,9):
            for N in np.unique(np.logspace(1.5,4.7,90).astype(int)):
                p=np.clip(binom.sf(k-1,N,g.exp.values),1e-9,1-1e-9); ll=np.sum(np.where(g.det,np.log(p),np.log(1-p)))
                if best is None or ll>best[0]: best=(ll,k,N)
        ll,k,N=best; ng=g.ng.iloc[0]
        # compare with logistic AIC
        lg=sm.GLM(g.det.astype(float),sm.add_constant(np.log10(g.exp)),family=sm.families.Binomial()).fit()
        ms.append(dict(assay=a,cond=c,ng=ng,k_min_alt=k,N_eff=N,GE_input=ng*GE_PER_NG,recovery=N/(ng*GE_PER_NG),AIC_binom=-2*ll+4,AIC_logit=lg.aic,
                       LoD95_binom=float(next((v for v in np.logspace(-4,-1,400) if binom.sf(k-1,N,v)>=0.95),np.nan))))
        xs=np.logspace(-4,-1.3,200); ax.plot(xs*100,binom.sf(k-1,N,xs),color=EXTRA[i],label=f'{c.replace("_"," ")}: N={N}, k={k}')
        s=g.groupby(pd.qcut(np.log10(g.exp),6),observed=True).agg(x=('exp','median'),y=('det','mean')); ax.plot(s.x*100,s.y,'o',color=EXTRA[i],ms=5)
    ax.set_xscale('log'); ax.set_title(a,loc='left'); ax.set_xlabel('Expected VAF (%)'); ax.legend(fontsize=7,loc='upper left')
axs[0].set_ylabel('P(detect)'); fig.suptitle('Binomial molecular-sampling model: N informative molecules, k supporting reads required',x=0.01,ha='left',y=1.06)
fig.savefig(FIG+'11_molecular_sampling.png')
ms=pd.DataFrame(ms); print(ms.round(4).to_string()); ms.to_csv(W+'molecular_model.csv',index=False); R['molmodel']=ms.round(5).to_dict('records')
# ---- 3d false-positive prediction (ML)
C=pd.read_csv(W+'calls_BE_labeled.csv.gz',low_memory=False)
C=C[(C.tru|C.FP)&C.assay.isin(A4)].copy()
C['y']=C.FP.astype(int)
C['lvaf']=np.log10(C.vaf.clip(1e-5)); C['ldp']=np.log10(np.where(C.assay=='ROC',C.dp2,C.dp).astype(float)); C['lad']=np.log10(C.ad.clip(0.5))
C['strand_bal']=np.minimum(C.sf,C.sr)/(C.sf+C.sr)
C['sub']=[subclass(r,a) for r,a in zip(C.ref,C.alt)]
C['is_indel']=(C.vtype=='indel').astype(int); C['ctx_CT']=(C['sub']=='C>T').astype(int)
C['len']=(C.ref.str.len()-C.alt.str.len()).abs()
for col in ['assay','sub']: C[col+'_c']=C[col].astype('category').cat.codes
C['lng']=np.log10(C.ng); C['plasma']=C['sample'].str.contains('p').astype(int)
feats=['lvaf','ldp','lad','strand_bal','is_indel','len','sub_c','assay_c','lng','plasma']
Xf=C[feats].values; y=C.y.values
clf=lambda: HistGradientBoostingClassifier(max_iter=250,learning_rate=0.05,max_leaf_nodes=15,categorical_features=[feats.index('sub_c'),feats.index('assay_c')],random_state=0)
oof=np.zeros(len(C))
for tr,te in GroupKFold(5).split(Xf,y,groups=C.key):
    m=clf().fit(Xf[tr],y[tr]); oof[te]=m.predict_proba(Xf[te])[:,1]
R['fp_auc_groupcv']=roc_auc_score(y,oof)
low=C.vaf<0.005; R['fp_auc_lowvaf']=roc_auc_score(y[low],oof[low]); R['fp_auc_vaf_only']=roc_auc_score(y,-C.lvaf)
R['fp_auc_vaf_only_lowvaf']=roc_auc_score(y[low],-C.lvaf[low])
C['fp_score']=oof
# generalizability: leave-one-assay-out, leave-one-site-out
lo={}
for a in A4:
    tr=C.assay!=a; m=clf().fit(Xf[tr],y[tr]); p=m.predict_proba(Xf[~tr])[:,1]; lo[a]=roc_auc_score(y[~tr],p) if y[~tr].min()!=y[~tr].max() else None
R['fp_auc_LOAO']=lo
ls={}
for s in C.site.unique():
    tr=C.site!=s; te=~tr
    if y[te].min()==y[te].max(): continue
    m=clf().fit(Xf[tr],y[tr]); ls[s]=roc_auc_score(y[te],m.predict_proba(Xf[te])[:,1])
R['fp_auc_LOSO']=ls
print({k:R[k] for k in ['fp_auc_groupcv','fp_auc_lowvaf','fp_auc_vaf_only','fp_auc_vaf_only_lowvaf','fp_auc_LOAO']}); print('LOSO',ls)
# permutation importance on a held-out split
tr,te=next(GroupKFold(4).split(Xf,y,groups=C.key)); m=clf().fit(Xf[tr],y[tr])
pi=permutation_importance(m,Xf[te],y[te],scoring='roc_auc',n_repeats=10,random_state=0)
imp=pd.Series(pi.importances_mean,index=feats).sort_values(); print(imp.round(4)); R['fp_importance']=imp.round(4).to_dict()
names={'lvaf':'VAF (log)','ldp':'Depth (log)','lad':'Alt reads (log)','strand_bal':'Strand balance','is_indel':'Indel','len':'Indel length','sub_c':'Substitution class','assay_c':'Assay','lng':'DNA input','plasma':'Plasma matrix'}
fig,axs=plt.subplots(1,2,figsize=(12,3.8))
ax=axs[0]; ax.barh([names[i] for i in imp.index],imp.values,color='#257de0',height=.6); ax.set_xlabel('Permutation importance (drop in AUC)'); ax.set_title('False-positive classifier: feature importance',loc='left')
ax=axs[1]
from sklearn.metrics import roc_curve
for nm,sc,col in [('Gradient boosting (all features)',oof,'#257de0'),('VAF only',-C.lvaf.values,'#f47230')]:
    fpr,tpr,_=roc_curve(y,sc); ax.plot(fpr,tpr,color=col,label=f'{nm}: AUC {roc_auc_score(y,sc):.3f}')
ax.plot([0,1],[0,1],color='#c4c4c4',lw=1); ax.set_xlabel('False-positive rate (true variants flagged)'); ax.set_ylabel('Artifacts flagged'); ax.legend(fontsize=8,loc='lower right'); ax.set_title('Grouped 5-fold CV (by variant)',loc='left')
fig.savefig(FIG+'12_fp_classifier.png')
# ---- 3e detection threshold optimization (VAF cutoff and classifier cutoff), non-IS E samples at 25 ng
thr=[]; fig,ax=plt.subplots(figsize=(6.8,4))
for a in A4:
    cond=('EfIS',25) if a=='IDT' else ('Ef',25)
    tot_truth=len(M[(M.assay==a)&(M['sample']==cond[0])&(M.ng==cond[1])]); nlib=M[(M.assay==a)&(M['sample']==cond[0])&(M.ng==cond[1])].lib.nunique()
    g=C[(C.assay==a)&(C['sample']==cond[0])&(C.ng==cond[1])]
    rows=[]
    for t in np.r_[0,np.logspace(-3.5,-1.5,40)]:
        h=g[g.vaf>=t]; tp=h.tru.sum(); fp=h.FP.sum(); fn=tot_truth-tp
        rows.append(dict(t=t,sens=tp/tot_truth,fp_lib=fp/nlib,f1=2*tp/(2*tp+fp+fn)))
    rr=pd.DataFrame(rows); b=rr.loc[rr.f1.idxmax()]
    rows2=[]
    for t in np.linspace(0,1,101):
        h=g[g.fp_score<=t]; tp=h.tru.sum(); fp=h.FP.sum(); fn=tot_truth-tp; rows2.append(dict(t=t,sens=tp/tot_truth,fp_lib=fp/nlib,f1=2*tp/(2*tp+fp+fn)))
    r2=pd.DataFrame(rows2); b2=r2.loc[r2.f1.idxmax()]
    base=rr.iloc[0]
    thr.append(dict(assay=a,base_sens=base.sens,base_fp_lib=base.fp_lib,base_f1=base.f1,best_vaf_cut=b.t,vafcut_sens=b.sens,vafcut_fp_lib=b.fp_lib,vafcut_f1=b.f1,
                    ml_cut=b2.t,ml_sens=b2.sens,ml_fp_lib=b2.fp_lib,ml_f1=b2.f1))
    ax.plot(rr.fp_lib,rr.sens,color=COL[a],label=f'{a} VAF cutoff'); ax.plot(r2.fp_lib,r2.sens,color=COL[a],ls='--',lw=1.5)
ax.set_xscale('symlog',linthresh=1); ax.set_xlabel('False positives per library'); ax.set_ylabel('Sensitivity (Lbx-low 25 ng)'); ax.legend(fontsize=8); ax.set_title('Threshold trade-off: VAF cutoff (solid) vs classifier score (dashed)',loc='left',fontsize=9)
fig.savefig(FIG+'13_threshold_optimization.png')
thr=pd.DataFrame(thr).round(4); print(thr.to_string()); R['thresholds']=thr.to_dict('records')
# ---- 3f model generalizability: LoD model trained on other sites -> held-out site
gen=[]
for a in A4:
    g=M[(M.assay==a)&(M.base=='E')].copy(); g['lv']=np.log10(g.exp); g['lng']=np.log10(g.ng); g['y']=g.det.astype(int); g['smp']=g['sample'].astype(str)
    for s in g.site.unique():
        tr=g[g.site!=s]; te=g[g.site==s]
        rr=smf.glm('y ~ lv + lng + smp',tr,family=sm.families.Binomial()).fit(); p=rr.predict(te)
        gen.append(dict(assay=a,held_out_site=s,auc=roc_auc_score(te.y,p),brier=brier_score_loss(te.y,p),obs=te.y.mean(),pred=p.mean()))
gen=pd.DataFrame(gen).round(3); print(gen.to_string()); R['lod_transfer']=gen.to_dict('records')
json.dump(R,open(W+'s3.json','w'),default=str,indent=1)
C.to_csv(W+'fp_scored.csv.gz',index=False)
