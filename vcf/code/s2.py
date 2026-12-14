import os, sys, json, pickle; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from core import *; from plotstyle import *
import statsmodels.api as sm
df=load(); T=pd.read_csv(W+'truth_ref.csv'); M=detmatrix(df,T)
M['cond']=M['sample']+'_'+M.ng.astype(str)+'ng'
C=pd.read_csv(W+'calls_BE_labeled.csv.gz',low_memory=False)
A=['BRP','IDT','ILM','ROC','TFS']; R={}
prim={'BRP':'Ef_25ng','IDT':'EfIS_25ng','ILM':'Ef_25ng','ROC':'Ef_25ng','TFS':'Ef_25ng'}
# ---- 2a panel coverage
def bed(p,cols=3):
    b=pd.read_csv(BED+p,sep='\t',header=None,comment='t'); return b
beds={'BRP':'LBx_BRP_hg19.bed','IDT':'LBx_IDT_hg19.bed','ILM':'LBx_ILM_hg19.bed','ROC':'LBx_ROC_hg38.bed','TFS':'LBx_TFS_pre-defined_Hotspots_hg19.bed'}
def bp_set(b):
    s=set()
    for c,x,y in zip(b[0],b[1],b[2]):
        s.update((c,i) for i in range(x,y))
    return s
S={k:bp_set(bed(v)) for k,v in beds.items()}
genes={}
for k in ['BRP','IDT']:
    b=bed(beds[k]); g=b[3].astype(str)
    if k=='IDT': g=g.str.extract(r'\((\w+)\)')[0]
    genes[k]=set(g.dropna())
pan=pd.DataFrame([dict(panel=k,kb=len(v)/1000) for k,v in S.items()])
ov=pd.DataFrame({a:{b:len(S[a]&S[b])/1000 for b in ['BRP','IDT','ILM','TFS']} for a in ['BRP','IDT','ILM','TFS']}).round(1)
print(pan); print(ov); R['panel_kb']=pan.to_dict('records'); R['overlap_kb']=ov.to_dict()
R['genes']={k:len(v) for k,v in genes.items()}; R['genes_shared_BRP_IDT']=len(genes['BRP']&genes['IDT'])
# depth: per-library median depth of truth calls (ROC: dp2 deduplicated high-confidence; others dp)
c=df[df.call&df.base.isin(['E'])].copy()
c['dpu']=np.where(c.assay=='ROC',c.dp2,c.dp)
tk=set(zip(T.assay,T.key)); c=c[[ (a,k) in tk for a,k in zip(c.assay,c.key)]]
dep=c.groupby(['assay','sample','ng','lib']).dpu.median().reset_index()
print(dep.groupby(['assay','sample','ng']).dpu.median()); R['depth']=dep.groupby(['assay','sample','ng']).dpu.median().reset_index().to_dict('records')
fig,axs=plt.subplots(1,2,figsize=(11,3.6))
ax=axs[0]
for i,a in enumerate(['BRP','IDT','ILM','ROC','TFS']):
    kb=len(S[a])/1000; ax.barh(i,kb,color=COL[a],height=.6); ax.text(kb*1.1,i,f'{kb:,.1f} kb',va='center',fontsize=9)
ax.set_xscale('log'); ax.set_yticks(range(5)); ax.set_yticklabels(['BRP','IDT','ILM','ROC (hg38)','TFS hotspots']); ax.set_xlabel('Target territory (kb, log)'); ax.set_title('Panel footprint',loc='left')
ax=axs[1]
for i,a in enumerate(A):
    d=dep[(dep.assay==a)&(dep.ng==25)&(dep['sample'].isin(['Ef','EfIS']))].dpu
    ax.scatter(np.full(len(d),i)+np.random.default_rng(0).normal(0,.05,len(d)),d,color=COL[a],s=14)
ax.set_xticks(range(5)); ax.set_xticklabels(['BRP','IDT','ILM','ROC\n(dedup DP2)','TFS\n(FDP)']); ax.set_yscale('log'); ax.set_ylabel('Median depth at truth variants / library')
ax.set_title('Depth per library, Lbx-low 25 ng',loc='left'); fig.savefig(FIG+'06_panel_coverage_depth.png')
# ---- 2b cross-panel benchmarking (hg19 assays sharing coordinates)
obsD=df[(df.base=='D')&df.call].groupby(['assay','key']).vaf.median()
T=T.assign(vafD=[obsD.get((a,k),np.nan) for a,k in zip(T.assay,T.key)])
tb=T[T.assay=='BRP'].set_index('key'); ti=T[T.assay=='IDT'].set_index('key'); tl=T[T.assay=='ILM'].set_index('key')
shared=tb.index.intersection(ti.index)
# variants in overlapping territory: truth in one, inside the other's bed
def inbed(keys,s):
    return [ (k.split(':')[0],int(k.split(':')[1])-1) in s for k in keys]
b_in_i=tb.index[inbed(tb.index,S['IDT'])]; i_in_b=ti.index[inbed(ti.index,S['BRP'])]
R['cross']=dict(BRP_truth_in_IDT_bed=len(b_in_i),IDT_truth_in_BRP_bed=len(i_in_b),shared_truth=len(shared),
               vafD_spearman=float(pd.concat([tb.loc[shared,'vafD'],ti.loc[shared,'vafD']],axis=1).corr('spearman').iloc[0,1]) if len(shared)>3 else None)
# detection concordance in Ep 25ng (both non-IS, same matrix)
e=M[(M.cond=='Ep_25ng')&M.key.isin(shared)].groupby(['key','assay']).det.mean().unstack()
R['cross']['Ep_det_rate_shared']=e.mean().round(3).to_dict()
R['cross']['Ep_det_rate_corr']=float(e.corr().iloc[0,1])
for x,y,tx,ty in [('BRP','ILM',tb,tl),('IDT','ILM',ti,tl)]:
    sh=tx.index.intersection(ty.index); R['cross'][f'{x}_{y}_shared']=len(sh)
    R['cross'][f'{x}_in_{y}_bed']=int(sum(inbed(tx.index,S[y]))); R['cross'][f'{x}_{y}_vafD_rho']=float(pd.concat([tx.loc[sh,'vafD'],ty.loc[sh,'vafD']],axis=1).corr('spearman').iloc[0,1])
    e2=M[(M.cond=='Ep_25ng')&M.key.isin(sh)].groupby(['key','assay']).det.mean().unstack(); R['cross'][f'{x}_{y}_Ep_det']=e2[[x,y]].mean().round(3).to_dict()
# union truth across hg19 panels -> consensus status
U=T[T.assay.isin(['BRP','IDT','ILM'])]
M_=M
cons=[]
for k,g in U.groupby('key'):
    ch,p=k.split(':')[0],int(k.split(':')[1])-1
    cov=[a for a in ['BRP','IDT','ILM'] if (ch,p) in S[a]]; called=list(g.assay)
    cons.append(dict(key=k,covered=len(cov),called=int(sum(1 for a in cov if ((M.assay==a)&(M.key==k)&(M.cond=='Ep_25ng')&M.det).any())),vafD=g.vafA.median()*0.2))
cons=pd.DataFrame(cons); R['cross']['union_truth_hg19']=len(cons)
R['cross']['multi_covered']=int((cons.covered>=2).sum()); R['cross']['multi_covered_all_called']=int(((cons.covered>=2)&(cons.called==cons.covered)).sum())
mc=cons[cons.covered>=2]; R['cross']['discordant_med_vafD']=float(mc[mc.called<mc.covered].vafD.median()); R['cross']['concordant_med_vafD']=float(mc[mc.called==mc.covered].vafD.median())
print(R['cross'])
fig,axs=plt.subplots(1,2,figsize=(10,3.8))
ax=axs[0]; ax.loglog(tb.loc[shared,'vafD']*100,ti.loc[shared,'vafD']*100,'o',color='#6a4ce2',ms=5); ax.plot([.2,30],[.2,30],color='#666666',lw=1)
ax.set_xlabel('BRP VAF in Lbx-high (%)'); ax.set_ylabel('IDT VAF in Lbx-high (%)'); ax.set_title(f'Shared truth variants (n={len(shared)})',loc='left')
ax=axs[1]; ax.scatter(e['BRP'],e['IDT'],color='#6a4ce2',s=18,alpha=.7); ax.set_xlabel('BRP detection rate (plasma, 25 ng)'); ax.set_ylabel('IDT detection rate (plasma, 25 ng)')
ax.set_title('Per-variant detection concordance',loc='left'); fig.savefig(FIG+'07_cross_panel.png')
# ---- 2c sequence context
M['sub']=M.key.map(T.drop_duplicates('key').set_index('key')['sub'])
C['sub']=[subclass(r,a) for r,a in zip(C.ref,C.alt)]
sp=M[M.cond==M.assay.map(prim)].groupby(['assay','sub']).agg(sens=('det','mean'),nvar=('key','nunique'),exp=('exp','median')).round(3)
fpspec=C[C.FP].groupby(['assay','sub']).size().unstack(fill_value=0); fpspec=fpspec.div(fpspec.sum(1),axis=0).round(3)
tspec=T.groupby(['assay','sub']).size().unstack(fill_value=0); tspec=tspec.div(tspec.sum(1),axis=0).round(3)
print(sp); print('FP spectrum\n',fpspec); print('truth spectrum\n',tspec)
R['ctx_sens']=sp.reset_index().to_dict('records'); R['fp_spectrum']=fpspec.to_dict('index'); R['truth_spectrum']=tspec.to_dict('index')
order=['C>A','C>G','C>T','T>A','T>C','T>G','indel','MNV']
fig,axs=plt.subplots(1,4,figsize=(16,3.6),sharey=True)
for ax,a in zip(axs,['BRP','IDT','ILM','ROC']):
    x=np.arange(len(order)); f=fpspec.reindex(columns=order,fill_value=0).loc[a]; t=tspec.reindex(columns=order,fill_value=0).loc[a]
    ax.bar(x-.2,t,.38,color='#9dc8f7',label='truth (Sample A) variants'); ax.bar(x+.2,f,.38,color=COL[a],label='false positives')
    ax.set_xticks(x); ax.set_xticklabels(order,rotation=45); ax.set_title(a,loc='left')
axs[0].set_ylabel('Fraction of calls'); axs[0].legend(fontsize=8); fig.suptitle('Mutation spectrum: true variants vs false positives (B and E samples)',x=0.01,ha='left',y=1.06)
fig.savefig(FIG+'08_spectrum.png')
# homopolymer context from IDT flanks (hg19 positions shared with BRP/TFS)
ctx=df[(df.assay=='IDT')&(df.lseq.astype(str).str.len()>=5)].drop_duplicates(['chrom','pos'])[['chrom','pos','lseq','rseq']]
def hp(l,r,ref):
    l=str(l); r=str(r); b=r[0] if r else ''
    run=1; i=1
    while i<len(r) and r[i]==b: run+=1; i+=1
    j=len(l)-1
    while j>=0 and l[j]==b: run+=1; j-=1
    return run
ctx['hp']=[hp(l,r,None) for l,r in zip(ctx.lseq,ctx.rseq)]
ctx['gc']=[ (str(l)+str(r)).count('G')+(str(l)+str(r)).count('C') for l,r in zip(ctx.lseq,ctx.rseq)]
ctx['gc']=ctx.gc/40
ctxk=ctx.set_index(ctx.chrom+':'+ctx.pos.astype(str))
for nm,d in [('truth',M[M.cond==M.assay.map(prim)])]:
    d=d.assign(pk=d.chrom+':'+d.pos.astype(str)); d=d[d.pk.isin(ctxk.index)]
    d['hp']=d.pk.map(ctxk.hp); d['gc']=d.pk.map(ctxk.gc)
    hpt=d.groupby(pd.cut(d.hp,[0,1,2,3,20])).det.agg(['mean','count']).round(3); gct=d.groupby(pd.cut(d.gc,[0,.4,.5,.6,1])).det.agg(['mean','count']).round(3)
    print('hp',hpt); print('gc',gct); R['hp_sens']=hpt.reset_index().astype(str).to_dict('records'); R['gc_sens']=gct.reset_index().astype(str).to_dict('records')
fp=C[C.FP].assign(pk=lambda d:d.chrom+':'+d.pos.astype(str)); fp=fp[fp.pk.isin(ctxk.index)]
tp=C[C.tru].assign(pk=lambda d:d.chrom+':'+d.pos.astype(str)); tp=tp[tp.pk.isin(ctxk.index)]
R['hp_fp_vs_tp']=dict(fp_hp_ge3=float((fp.pk.map(ctxk.hp)>=3).mean()),tp_hp_ge3=float((tp.pk.map(ctxk.hp)>=3).mean()),n_fp=len(fp),n_tp=len(tp))
print(R['hp_fp_vs_tp'])
# ---- 2d systematic artifacts: recurrent FP sites
art=C[C.FP].groupby(['assay','key']).agg(nlib=('lib','nunique'),nsite=('site','nunique'),vaf=('vaf','median'),samples=('sample',lambda s:','.join(sorted(set(s))))).reset_index()
tot=C[C.FP].groupby('assay').size()
rec=art[art.nlib>=3]
summ=pd.DataFrame({'FP_calls':tot,'distinct_sites':art.groupby('assay').size(),'recurrent_sites(>=3 libs)':rec.groupby('assay').size(),
   'calls_at_recurrent':C[C.FP].merge(rec[['assay','key']]).groupby('assay').size(),'multi_site_recurrent':rec[rec.nsite>=2].groupby('assay').size()}).fillna(0)
summ['frac_calls_recurrent']=(summ.calls_at_recurrent/summ.FP_calls).round(3)
print(summ); R['artifacts']=summ.reset_index().to_dict('records')
top=rec.sort_values('nlib',ascending=False).groupby('assay').head(5); print(top.to_string()); R['top_artifacts']=top.round(5).to_dict('records')
top.to_csv(W+'recurrent_artifacts.csv',index=False); rec.to_csv(TAB+'recurrent_artifacts.csv',index=False)
# ---- 2e difficult-to-detect variants: per-variant residual vs logistic model
diff=[]
for a in ['BRP','IDT','ILM','ROC']:
    g=M[(M.assay==a)&(M.base=='E')]
    X=sm.add_constant(np.log10(g.exp)); r=sm.GLM(g.det.astype(float),X,family=sm.families.Binomial()).fit()
    g=g.assign(p=r.predict(X)); v=g.groupby('key').agg(obs=('det','mean'),pred=('p','mean'),exp=('exp','first'),sub=('sub','first'),vtype=('vtype','first'),n=('det','size'))
    v['resid']=v.obs-v.pred; v['assay']=a
    diff.append(v.reset_index())
diff=pd.concat(diff); hard=diff[(diff.resid<-0.35)]
print(hard.groupby('assay').size(), hard.sort_values('resid').head(12).round(3).to_string())
R['hard_counts']=hard.groupby('assay').size().to_dict(); R['hard_top']=hard.sort_values('resid').head(12).round(4).to_dict('records')
hs=hard.groupby('assay')['vtype'].apply(lambda s:(s=='indel').mean()).round(3).to_dict(); R['hard_indel_frac']=hs; R['all_indel_frac']=diff.groupby('assay')['vtype'].apply(lambda s:(s=='indel').mean()).round(3).to_dict()
hb=set(hard[hard.assay=='BRP'].key); hi=set(hard[hard.assay=='IDT'].key); R['hard_shared_BRP_IDT']=len(hb&hi); R['hard_BRP_also_IDT_truth']=len(hb&set(ti.index))
diff.to_csv(W+'per_variant_residuals.csv',index=False)
# ---- 2f QC metrics vs performance (per library)
lib=M[M.base=='E'].groupby(['assay','lib','cond','site']).det.mean().rename('sens').reset_index()
lib=lib.merge(dep[['lib','dpu']],on='lib',how='left')
fpl=C[C.FP].groupby('lib').size().rename('fp'); lib['fp']=lib.lib.map(fpl).fillna(0)
qc=[]
from scipy.stats import spearmanr
for a in ['BRP','IDT','ILM','ROC']:
    g=lib[lib.assay==a].dropna(subset=['dpu']); r1=spearmanr(g.dpu,g.sens); r2=spearmanr(g.dpu,g.fp)
    qc.append(dict(assay=a,n_lib=len(g),rho_depth_sens=r1.statistic,p1=r1.pvalue,rho_depth_fp=r2.statistic,p2=r2.pvalue))
qc=pd.DataFrame(qc).round(4); print(qc); R['qc']=qc.to_dict('records')
fig,ax=plt.subplots(figsize=(6.2,4))
for a in ['BRP','IDT','ILM','ROC']:
    g=lib[lib.assay==a]; ax.scatter(g.dpu,g.sens,color=COL[a],s=18,label=a,alpha=.85)
ax.set_xscale('log'); ax.set_xlabel('Median depth at truth variants (library)'); ax.set_ylabel('Library sensitivity (Lbx-low, all inputs)'); ax.legend(); ax.set_title('QC metric vs sensitivity',loc='left')
fig.savefig(FIG+'09_qc_depth_vs_sens.png')
lib.to_csv(W+'library_qc.csv',index=False)
json.dump(R,open(W+'s2.json','w'),default=str,indent=1)
