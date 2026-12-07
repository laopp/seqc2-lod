#!/usr/bin/env python3
"""SEQC2 IDT xGen ctDNA (ST04 LIB1) LoD analysis: background error, sensitivity, input vs unique coverage,
saturation, consensus error suppression, LoD modelling. Writes tables to results/ and figures to figures/."""
import os, sys, gzip, json, subprocess
import numpy as np, pandas as pd
from scipy import stats, optimize
sys.path.insert(0, os.path.dirname(__file__))
from lodlib import *

WORK = os.environ.get("WORK", f"{L}/work")
OUT = os.environ.get("OUT", f"{L}/results"); os.makedirs(OUT, exist_ok=True)
SAMPLES_USE = [s for s in os.environ.get("SAMPLES", ",".join(SAMPLES)).split(",") if os.path.exists(f"{WORK}/{s}/post.done")]
N_PAIRS = float(os.environ.get("NPAIRS", 40e6))
REF = f"{L}/ref/Homo_sapiens_assembly38.fasta"; BEDM = f"{L}/truth/IDT2_hg38.merged.bed"
GE_PER_NG = 1000 / 3.3  # haploid genome equivalents per ng (3.3 pg per haploid genome)
ALPHA = 1e-6
print("samples:", SAMPLES_USE)

def ensure_mol_pile(s):
    p = f"{WORK}/{s}/mol.pile.tsv.gz"
    if not os.path.exists(p):
        cmd = (f"bcftools mpileup -f {REF} -R {BEDM} -a AD,ADF,ADR -Q 20 -q 20 -d 100000000 -B -I -Ou {WORK}/{s}/duplex.bam 2>/dev/null"
               f" | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t[%AD]\\t[%ADF]\\t[%ADR]\\n' | gzip -1 > {p}")
        subprocess.run(cmd, shell=True, check=True, env={**os.environ, "PATH": os.environ.get("BIO_ENV", "/opt/mamba/envs/bio") + "/bin:" + os.environ["PATH"]})
    return p

# ---------- load pileups ----------
kn = read_bed(f"{L}/truth/KN_idt.bed")
kp = read_kp(); kp_snv = kp[(kp.type == "SNV") & (kp.ref.str.len() == 1) & (kp.alt.str.len() == 1)].copy()
kp_keys = set(zip(kp.chrom, kp.pos))
piles = {}
for s in SAMPLES_USE:
    ensure_mol_pile(s)
    for t in TIERS:
        f = f"{WORK}/{s}/{t}.f.pile.tsv.gz"  # NM<=2-filtered (removes internal-standard spike-in molecules)
        if not os.path.exists(f) and os.environ.get("ALLOW_UNFILTERED"):
            f = f"{WORK}/{s}/{t}.pile.tsv.gz"
        if os.path.exists(f):
            d = load_pile(f); d["sample"], d["tier"] = s, t; piles[(s, t)] = d
allp = pd.concat(piles.values(), ignore_index=True)
allp = allp[allp.ref.isin(list(BASES))]
allp["is_kn"] = in_bed(allp, kn)
allp["is_kp"] = [k in kp_keys for k in zip(allp.chrom, allp.pos)]
allp["refc"] = allp.lookup if False else allp[["A", "C", "G", "T"]].to_numpy()[np.arange(len(allp)), allp.ref.map("ACGT".index).to_numpy()]
allp["nonref"] = allp.dp - allp.refc

# ---------- 1. background error at known-negative positions ----------
neg = allp[allp.is_kn & ~allp.is_kp].copy()
# flag residual recurrent sites using the sample with no sample-A DNA (BfIS): non-ref fraction > 0.1% with >= 3 alt
# molecules in the filtered molecule-consensus tier (residual IS markers, B-specific low-level variants, systematic artefacts);
# fall back to raw-tier recurrence across samples if BfIS is unavailable
if "BfIS_25ng" in SAMPLES_USE and ("BfIS_25ng", "mol") in piles:
    b = neg[(neg["sample"] == "BfIS_25ng") & (neg.tier == "mol")]
    art_sites = set(zip(*b[(b.nonref / b.dp.clip(lower=1) > 0.001) & (b.nonref >= 3)][["chrom", "pos"]].values.T)) if len(b) else set()
else:
    raw_neg = neg[neg.tier == "raw"].assign(f=lambda d: d.nonref / d.dp.clip(lower=1))
    flag = raw_neg[raw_neg.f > 0.005].groupby(["chrom", "pos"]).size()
    art_sites = set(flag[flag >= max(1, min(2, len(SAMPLES_USE)))].index)
pd.DataFrame(sorted(art_sites), columns=["chrom", "pos"]).to_csv(f"{OUT}/artefact_sites.tsv", sep="\t", index=False)
neg["artefact"] = [k in art_sites for k in zip(neg.chrom, neg.pos)]
negc = neg[~neg.artefact & (neg.dp > 0)]
err_rows = []
for (s, t), g in negc.groupby(["sample", "tier"]):
    row = dict(sample=s, tier=t, positions=len(g), bases=int(g.dp.sum()), errors=int(g.nonref.sum()),
               median_depth=float(g.dp.median()))
    row["error_rate"] = row["errors"] / row["bases"]
    lo, hi = stats.beta.ppf([0.025, 0.975], row["errors"] + 0.5, row["bases"] - row["errors"] + 0.5)
    row["ci_lo"], row["ci_hi"] = lo, hi
    for r in BASES:
        gr = g[g.ref == r]
        for a in BASES:
            if a != r:
                row[f"{r}>{a}"] = gr[a].sum() / max(gr.dp.sum(), 1)
                row[f"n_{r}>{a}"] = int(gr[a].sum()); row[f"d_{r}"] = int(gr.dp.sum())
    err_rows.append(row)
err = pd.DataFrame(err_rows); err.to_csv(f"{OUT}/background_error.tsv", sep="\t", index=False)
# collapsed 6-class table
cls_rows = []
for _, r in err.iterrows():
    agg = {}
    for ref in BASES:
        for a in BASES:
            if a == ref: continue
            c = subst_class(ref, a); n, d = agg.get(c, (0, 0)); agg[c] = (n + r[f"n_{ref}>{a}"], d + r[f"d_{ref}"])
    for c, (n, d) in agg.items():
        cls_rows.append(dict(sample=r["sample"], tier=r["tier"], cls=c, errors=n, bases=d, rate=n / max(d, 1)))
cls = pd.DataFrame(cls_rows); cls.to_csv(f"{OUT}/background_error_by_class.tsv", sep="\t", index=False)

# per-specific-substitution background (pooled across samples per tier) used by the caller, floored at 1/bases
bg = {}
for t, g in err.groupby("tier"):
    for ref in BASES:
        d = g[f"d_{ref}"].sum()
        for a in BASES:
            if a != ref:
                bg[(t, ref, a)] = max(g[f"n_{ref}>{a}"].sum(), 1) / max(d, 1)

def call(alt, dp, e):
    """one-sided binomial test of alt count vs background; called if p < ALPHA and alt >= 2"""
    p = stats.binom.sf(alt - 1, dp, e) if dp > 0 else 1.0
    return (p < ALPHA) & (alt >= 2), p

# specificity: apply caller to every non-ref allele at clean KN positions
fp_rows = []
for (s, t), g in negc.groupby(["sample", "tier"]):
    n_fp = 0; n_tests = 0
    for ref in BASES:
        gr = g[g.ref == ref]
        for a in BASES:
            if a == ref: continue
            e = bg[(t, ref, a)]
            p = stats.binom.sf(gr[a].values - 1, gr.dp.values, e)
            n_fp += int(((p < ALPHA) & (gr[a].values >= 2)).sum()); n_tests += len(gr)
    fp_rows.append(dict(sample=s, tier=t, tests=n_tests, false_positives=n_fp, fp_per_mb=n_fp / n_tests * 1e6))
fp = pd.DataFrame(fp_rows); fp.to_csv(f"{OUT}/false_positives_known_negatives.tsv", sep="\t", index=False)

# ---------- 2. sensitivity vs expected VAF ----------
key = allp.set_index(["sample", "tier", "chrom", "pos"])
sens = []
for s in SAMPLES_USE:
    for t in TIERS:
        if (s, t) not in piles: continue
        d = piles[(s, t)].set_index(["chrom", "pos"])
        for _, v in kp_snv.iterrows():
            k = (v.chrom, v.pos)
            if k in d.index:
                r = d.loc[k]; dp = int(r.dp); alt = int(r[v.alt]) if v.alt in BASES else 0
            else:
                dp, alt = 0, 0
            e = bg.get((t, v.ref, v.alt), 1e-4)
            called, p = call(alt, dp, e)
            sens.append(dict(sample=s, tier=t, chrom=v.chrom, pos=v.pos, ref=v.ref, alt=v.alt, vaf_A=v.vaf_A,
                             exp_vaf=v.vaf_A * FRAC_A[s], depth=dp, alt_count=alt, obs_vaf=alt / dp if dp else np.nan,
                             p=p, called=bool(called), cat=v["cat"]))
sens = pd.DataFrame(sens)
# exclude variants also present in B (shared germline): raw VAF in BfIS > 0.5%
if "BfIS_25ng" in SAMPLES_USE:
    b = sens[(sens["sample"] == "BfIS_25ng") & (sens.tier == "raw")].set_index(["chrom", "pos"]).obs_vaf
    shared = set(b[b > 0.005].index)
else:
    shared = set()
sens["in_B"] = [k in shared for k in zip(sens.chrom, sens.pos)]
sens["no_cov"] = sens.depth < 100
sens.to_csv(f"{OUT}/sensitivity_per_variant.tsv", sep="\t", index=False)
sv = sens[~sens.in_B & (sens["sample"] != "BfIS_25ng") & ~sens.no_cov]
# fitted mixture fraction (robust: median obs/exp ratio on molecule tier, variants with exp VAF >= 0.5%)
fit_frac = {}
for s, g in sv[(sv.tier == "mol") & (sv.exp_vaf >= 0.005)].groupby("sample"):
    fit_frac[s] = float(np.median(g.obs_vaf / g.vaf_A))
bins = [0, 0.001, 0.002, 0.004, 0.008, 0.016, 0.032, 1]
sv = sv.assign(vbin=pd.cut(sv.exp_vaf, bins))
sens_bin = sv.groupby(["sample", "tier", "vbin"], observed=True).agg(n=("called", "size"), detected=("called", "sum"),
            median_exp_vaf=("exp_vaf", "median")).reset_index()
sens_bin["sensitivity"] = sens_bin.detected / sens_bin.n
sens_bin.to_csv(f"{OUT}/sensitivity_by_vaf_bin.tsv", sep="\t", index=False)

# ---------- 3. DNA input vs unique molecular coverage ----------
tgt = allp[~allp.is_kp]
cov = tgt.groupby(["sample", "tier"]).dp.agg(median="median", mean="mean", p10=lambda x: x.quantile(0.1), p90=lambda x: x.quantile(0.9)).reset_index()
cov["input_ng"] = cov["sample"].map(NG); cov["genome_equivalents"] = cov.input_ng * GE_PER_NG
cov["conversion"] = cov["median"] / cov.genome_equivalents
cov.to_csv(f"{OUT}/coverage_vs_input.tsv", sep="\t", index=False)

# ---------- 4. saturation ----------
# On-target molecules: one duplex-caller consensus per molecule (min reads 1 1 0) overlapping the panel; aD/bD = reads per
# strand. Off-target molecules are excluded because off-target reads form low-duplication singletons that inflate counts.
def ontarget_hist(s):
    f = f"{WORK}/{s}/mol_ontarget_hist.tsv"
    if not os.path.exists(f):
        cmd = (f"samtools view -f 64 -F 0x900 -L {BEDM} {WORK}/{s}/duplex.bam | awk -F'\\t' '{{a=0;b=0; for(i=12;i<=NF;i++){{if($i~/^aD:i:/)a=substr($i,6); "
               f"else if($i~/^bD:i:/)b=substr($i,6)}} print a\"\\t\"b}}' | sort | uniq -c | awk '{{print $2\"\\t\"$3\"\\t\"$1}}' > {f}")
        subprocess.run(cmd, shell=True, check=True, env={**os.environ, "PATH": os.environ.get("BIO_ENV", "/opt/mamba/envs/bio") + "/bin:" + os.environ["PATH"]})
    h = pd.read_csv(f, sep="\t", header=None, names=["a", "b", "w"])
    return h.a.to_numpy(float), h.b.to_numpy(float), h.w.to_numpy(float)
def mol_table(path):
    m = pd.read_csv(path, sep="\t", header=None, names=["mol", "strand", "n"])
    w = m.pivot_table(index="mol", columns="strand", values="n", aggfunc="sum", fill_value=0)
    for c in ["A", "B"]:
        if c not in w: w[c] = 0
    return w["A"].to_numpy(float), w["B"].to_numpy(float)
def thin(nA, nB, w, p):
    qa, qb = 1 - (1 - p) ** nA, 1 - (1 - p) ** nB
    n = nA + nB
    ss3 = stats.binom.sf(2, nA.astype(int), p) + stats.binom.sf(2, nB.astype(int), p)
    return dict(molecules=float((w * (1 - (1 - p) ** n)).sum()), duplex_molecules=float((w * qa * qb).sum()),
                ss_families_ge3=float((w * ss3).sum()), reads_per_molecule=p * (w * n).sum() / max((w * (1 - (1 - p) ** n)).sum(), 1))
sat_rows, sub_rows, val_rows = [], [], []
fr = np.unique(np.concatenate([np.geomspace(0.002, 1, 40), [0.05, 0.1, 0.25, 0.5, 1]]))
hists = {}
for s in SAMPLES_USE:
    if not os.path.exists(f"{WORK}/{s}/duplex.bam"): continue
    nA, nB, w = ontarget_hist(s); hists[s] = (nA, nB, w)
    for p in fr:
        sat_rows.append(dict(sample=s, frac=p, read_pairs=p * N_PAIRS, **thin(nA, nB, w, p)))
    # validation of thinning against real downsampling + regrouping (genome-wide, same basis on both sides)
    f = f"{WORK}/{s}/mol_strand_counts.tsv.gz"
    if os.path.exists(f) and any(os.path.exists(f"{WORK}/{s}/sub_{x}.mol.tsv.gz") for x in [0.05, 0.1, 0.25, 0.5]):
        gA, gB = mol_table(f); one = np.ones_like(gA)
        for sub in [0.05, 0.1, 0.25, 0.5, 1.0]:
            th = thin(gA, gB, one, sub)
            sf = f"{WORK}/{s}/sub_{sub}.mol.tsv.gz"
            if sub == 1.0:
                real = dict(molecules=len(gA), duplex_molecules=int(((gA > 0) & (gB > 0)).sum()))
            elif os.path.exists(sf):
                a_, b_ = mol_table(sf); real = dict(molecules=len(a_), duplex_molecules=int(((a_ > 0) & (b_ > 0)).sum()))
            else:
                continue
            val_rows.append(dict(sample=s, frac=sub, read_pairs=sub * N_PAIRS, thinned_molecules=th["molecules"], real_molecules=real["molecules"],
                                 thinned_duplex=th["duplex_molecules"], real_duplex=real["duplex_molecules"]))
sat = pd.DataFrame(sat_rows); sat.to_csv(f"{OUT}/saturation_thinning.tsv", sep="\t", index=False)
pd.DataFrame(val_rows).to_csv(f"{OUT}/saturation_validation_genomewide.tsv", sep="\t", index=False)
subdf = pd.DataFrame(val_rows); subdf.to_csv(f"{OUT}/saturation_real_subsample.tsv", sep="\t", index=False)
# extrapolation: fit a zero-truncated negative binomial to per-strand family sizes (reads per strand family at the
# processed depth); total strand families C = observed / P(n>0). Unique molecules at fraction p (p>1 = deeper sequencing)
# follow C * (1 - (1 + p*m/k)^-k) per strand; duplex needs both strands, treated as independent.
def zt_nb_fit(vals, cnts):
    def nll(th):
        m, k = np.exp(th)
        pr = k / (k + m)
        lp = stats.nbinom.logpmf(vals, k, pr) - np.log1p(-stats.nbinom.pmf(0, k, pr))
        return -(cnts * lp).sum()
    r = optimize.minimize(nll, [np.log((vals * cnts).sum() / cnts.sum()), 0.0], method="Nelder-Mead")
    return np.exp(r.x)
ext = []; sat_ext = []
# Model: C_mol molecules on target; each has strand 1, and strand 2 with prob pi (strand loss); reads per strand family
# ~ NB(m, k). q(p) = P(strand family seen at depth fraction p). Seen molecules = C*(pi*(1-(1-q)^2) + (1-pi)*q),
# duplex = C*pi*q^2. m, k from a zero-truncated NB fit of strand-family sizes; pi and C solved from observed counts.
for s, (nA, nB, w) in hists.items():
    ss = pd.Series(np.concatenate([w, w]), index=np.concatenate([nA, nB]).astype(int)).groupby(level=0).sum()
    ss = ss[ss.index > 0]
    m, k = zt_nb_fit(ss.index.to_numpy(), ss.to_numpy())
    Q = lambda p: 1 - (1 + p * m / k) ** (-k)
    q1 = Q(1.0)
    obs_mol = w.sum(); obs_dup = w[(nA > 0) & (nB > 0)].sum()
    r = obs_dup / obs_mol  # = pi*q^2 / (pi*(1-(1-q)^2) + (1-pi)*q)
    pi = r * q1 / (q1 ** 2 - r * (q1 ** 2 - q1 * 1 + 0) - r * q1 * 0) if False else None
    # solve r*(pi*(2q - q^2) + (1-pi)*q) = pi*q^2 for pi
    pi = r * q1 / (q1 ** 2 - r * (2 * q1 - q1 ** 2) + r * q1)
    pi = float(np.clip(pi, 0, 1))
    seen = lambda p: pi * (1 - (1 - Q(p)) ** 2) + (1 - pi) * Q(p)
    C_mol = obs_mol / seen(1.0)
    for p in np.geomspace(0.01, 4.5, 80):
        sat_ext.append(dict(sample=s, frac=p, read_pairs=p * N_PAIRS, molecules=C_mol * seen(p), duplex_molecules=C_mol * pi * Q(p) ** 2))
    full = FULL_PAIRS[s] / N_PAIRS
    ext.append(dict(sample=s, ontarget_molecules_observed=obs_mol, ontarget_duplex_observed=obs_dup,
                    nb_mean_reads_per_strand_family=m, nb_size=k, strand_seen_prob_40M=q1, duplex_capable_fraction_pi=pi,
                    est_total_molecules=C_mol, mol_frac_recovered_at_40M=seen(1.0), duplex_frac_of_capable_at_40M=Q(1.0) ** 2,
                    full_run_pairs=FULL_PAIRS[s], pred_molecules_full_run=C_mol * seen(full), pred_duplex_full_run=C_mol * pi * Q(full) ** 2,
                    gain_molecules_full_vs_40M=seen(full) / seen(1.0), gain_duplex_full_vs_40M=(Q(full) / Q(1.0)) ** 2))
pd.DataFrame(sat_ext).to_csv(f"{OUT}/saturation_extrapolated.tsv", sep="\t", index=False)
pd.DataFrame(ext).to_csv(f"{OUT}/saturation_fit.tsv", sep="\t", index=False)

# ---------- 5/6. LoD modelling ----------
# empirical: logistic fit of detection vs log10(expected VAF) per sample x tier -> LoD95
lod_rows = []
for (s, t), g in sv.groupby(["sample", "tier"]):
    x = np.log10(g.exp_vaf.values); y = g.called.values.astype(float)
    def nll(b):
        z = np.clip(b[0] + b[1] * x, -30, 30); pr = 1 / (1 + np.exp(-z))
        return -np.sum(y * np.log(pr + 1e-12) + (1 - y) * np.log(1 - pr + 1e-12))
    if y.sum() in (0, len(y)):
        b0 = [np.nan, np.nan]
    else:
        b0 = optimize.minimize(nll, [5, 2], method="Nelder-Mead").x
    lod95 = 10 ** ((np.log(0.95 / 0.05) - b0[0]) / b0[1]) if b0[1] and b0[1] > 0 else np.nan
    lod_rows.append(dict(sample=s, tier=t, n_variants=len(g), detected=int(y.sum()), b0=b0[0], b1=b0[1],
                         lod95_vaf_empirical=lod95, median_depth=float(g.depth.median())))
lod = pd.DataFrame(lod_rows)
# theoretical: Poisson sampling of alt molecules at median depth N with the binomial calling threshold
def k_threshold(N, e):
    k = 2
    while stats.binom.sf(k - 1, N, e) >= ALPHA and k < N: k += 1
    return k
def p_detect(vaf, N, e):
    k = k_threshold(int(N), e)
    return stats.poisson.sf(k - 1, N * (vaf + e))
th = []
for _, r in lod.iterrows():
    e = np.mean([bg[(r.tier, "C", "T")], bg[(r.tier, "G", "A")]])  # use the dominant C>T class (conservative)
    N = r.median_depth
    v = np.geomspace(1e-5, 0.2, 400); pdv = np.array([p_detect(x, N, e) for x in v])
    lod95 = v[np.argmax(pdv >= 0.95)] if (pdv >= 0.95).any() else np.nan
    th.append(dict(lod95_vaf_poisson=lod95, k_threshold=k_threshold(int(N), e), bg_ct=e))
lod = pd.concat([lod, pd.DataFrame(th)], axis=1)
lod["fitted_fraction_A"] = lod["sample"].map(fit_frac)
lod.to_csv(f"{OUT}/lod_estimates.tsv", sep="\t", index=False)

PRIOR_M = 20000  # pseudo-depth of the class-rate prior for site-specific background
# ---------- 6b. variant-level LoD with site-specific background (BfIS used as a panel-of-normals) ----------
# For each known-positive SNV and each sample/tier: background e_site = (alt_B + e_class*M)/(depth_B + M), M=20000 (shrunk to class rate)
# from BfIS at that exact allele; local unique depth N from the sample; detection threshold k = smallest alt count with
# binomial tail < ALPHA; per-variant LoD95 = VAF at which Poisson(N*(VAF+e)) >= k with prob 0.95.
vl = []
if "BfIS_25ng" in SAMPLES_USE:
    for t in TIERS:
        if ("BfIS_25ng", t) not in piles: continue
        B = piles[("BfIS_25ng", t)].set_index(["chrom", "pos"])
        for s in SAMPLES_USE:
            if s == "BfIS_25ng" or (s, t) not in piles: continue
            g = sens[(sens["sample"] == s) & (sens.tier == t) & ~sens.in_B & (sens.depth >= 100)]
            for _, v in g.iterrows():
                k_ = (v.chrom, v.pos)
                if k_ in B.index:
                    b = B.loc[k_]; e0 = bg[(t, v.ref, v.alt)]; e_site = (int(b[v.alt]) + e0 * PRIOR_M) / (int(b.dp) + PRIOR_M)
                else:
                    e_site = np.nan
                e = max(bg[(t, v.ref, v.alt)], e_site if e_site == e_site else 0)
                N = int(v.depth); kk = 2
                while stats.binom.sf(kk - 1, N, e) >= ALPHA and kk < N: kk += 1
                # LoD95: solve Poisson tail = 0.95 for lambda, then VAF = lambda/N - e
                lam = optimize.brentq(lambda l: stats.poisson.sf(kk - 1, l) - 0.95, 1e-6, 1e4)
                p_site = stats.binom.sf(v.alt_count - 1, N, e)
                vl.append(dict(sample=s, tier=t, chrom=v.chrom, pos=v.pos, exp_vaf=v.exp_vaf, obs_vaf=v.obs_vaf,
                               depth=N, e_site=e, k=kk, lod95_vaf=max(lam / N - e, 0), called_site=(p_site < ALPHA) and v.alt_count >= 2,
                               called_pooled=v.called))
vl = pd.DataFrame(vl); vl.to_csv(f"{OUT}/variant_level_lod.tsv", sep="\t", index=False)
# specificity of the site-specific caller: leave-one-out is not possible with one Bf replicate, so evaluate on KN
# positions of Df/Ef using BfIS site rates
fp2 = []
if "BfIS_25ng" in SAMPLES_USE:
    for t in TIERS:
        Bn = negc[(negc["sample"] == "BfIS_25ng") & (negc.tier == t)].set_index(["chrom", "pos"])
        for s in SAMPLES_USE:
            if s == "BfIS_25ng": continue
            g = negc[(negc["sample"] == s) & (negc.tier == t)]
            if not len(g): continue
            j = g.join(Bn[["dp", "A", "C", "G", "T"]], on=["chrom", "pos"], rsuffix="_B")
            nfp = 0; nt = 0
            for ref in BASES:
                jr = j[j.ref == ref]
                for a in BASES:
                    if a == ref: continue
                    es = ((jr[a + "_B"].fillna(0) + bg[(t, ref, a)] * PRIOR_M) / (jr["dp_B"].fillna(0) + PRIOR_M)).values
                    e = np.maximum(bg[(t, ref, a)], es)
                    p = stats.binom.sf(jr[a].values - 1, jr.dp.values, e)
                    nfp += int(((p < ALPHA) & (jr[a].values >= 2)).sum()); nt += len(jr)
            fp2.append(dict(sample=s, tier=t, tests=nt, false_positives=nfp, fp_per_mb=nfp / nt * 1e6))
pd.DataFrame(fp2).to_csv(f"{OUT}/false_positives_site_specific.tsv", sep="\t", index=False)

is_rows = []
for s_ in SAMPLES_USE:
    for t_, suf in [("dup1", ""), ("dup1", ".f")]:
        f = f"{WORK}/{s_}/{t_}{suf}.pile.tsv.gz"
        if not os.path.exists(f): continue
        d = load_pile(f); d = d[d.ref.isin(list(BASES))]; d = d[in_bed(d, kn)]
        rc = d[["A", "C", "G", "T"]].to_numpy()[np.arange(len(d)), d.ref.map("ACGT".index).to_numpy()]
        d["nr"] = d.dp - rc
        is_rows.append(dict(sample=s_, tier=t_ + ("_NMfiltered" if suf else "_unfiltered"), sites_gt_1pct=int((d.nr / d.dp.clip(lower=1) > 0.01).sum()),
                            sites_gt_0p1pct=int((d.nr / d.dp.clip(lower=1) > 0.001).sum()), error_rate_all_sites=d.nr.sum() / d.dp.sum()))
pd.DataFrame(is_rows).to_csv(f"{OUT}/internal_standard_effect.tsv", sep="\t", index=False)
json.dump(dict(samples=SAMPLES_USE, n_kp_snv=len(kp_snv), shared_with_B=len(shared), artefact_sites=len(art_sites),
               fit_frac=fit_frac, bg=dict((f"{k[0]}:{k[1]}>{k[2]}", v) for k, v in bg.items())),
          open(f"{OUT}/summary.json", "w"), indent=1)
print("done")
