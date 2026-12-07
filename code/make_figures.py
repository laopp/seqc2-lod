#!/usr/bin/env python3
"""Figures for the SEQC2 IDT LoD analysis (reads results/*.tsv)."""
import os, sys, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy import stats
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
PCT = FuncFormatter(lambda v, _: f"{v*100:g}%")
def pctx(ax):
    ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0))); ax.xaxis.set_major_formatter(PCT); ax.xaxis.set_minor_formatter(NullFormatter())
sys.path.insert(0, os.path.dirname(__file__)); from lodlib import *
RES = os.environ.get("OUT", f"{L}/results"); FIG = os.environ.get("FIG", f"{L}/figures"); os.makedirs(FIG, exist_ok=True)
PAL = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
SCOL = dict(zip(SAMPLES, PAL[:5])); TCOL = dict(zip(TIERS, PAL[:6]))
SLAB = {"BfIS_25ng": "Bf 25 ng (0% A)", "DfIS_25ng": "Df 25 ng (20% A)", "EfIS_10ng": "Ef 10 ng (4% A)",
        "EfIS_25ng": "Ef 25 ng (4% A)", "EfIS_50ng": "Ef 50 ng (4% A)"}
TSHORT = {"raw": "Raw", "ssc": "Dedup SS", "ssc3": "SSC ≥3", "mol": "Molecule", "dup1": "Duplex ≥1+1", "dup2": "Duplex ≥2+2"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#999999",
                     "axes.labelcolor": "#191919", "xtick.color": "#666666", "ytick.color": "#666666",
                     "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight"})
def rd(f):
    try: return pd.read_csv(f"{RES}/{f}", sep="\t")
    except pd.errors.EmptyDataError: return pd.DataFrame()
err, cls, sens, sb, cov, sat, sub, lod = (rd(f) for f in ["background_error.tsv", "background_error_by_class.tsv",
    "sensitivity_per_variant.tsv", "sensitivity_by_vaf_bin.tsv", "coverage_vs_input.tsv", "saturation_thinning.tsv",
    "saturation_real_subsample.tsv", "lod_estimates.tsv"])
summ = json.load(open(f"{RES}/summary.json")); S = [s for s in SAMPLES if s in summ["samples"]]
TPLOT = [t for t in ["raw", "ssc", "ssc3", "mol", "dup1", "dup2"] if t in err.tier.unique()]

# 1. background error per tier
fig, ax = plt.subplots(figsize=(7.2, 3.6))
w = 0.8 / len(S)
for i, s in enumerate(S):
    g = err[err["sample"] == s].set_index("tier").reindex(TPLOT)
    x = np.arange(len(TPLOT)) + (i - (len(S) - 1) / 2) * w
    y = g.error_rate.clip(lower=1e-8)
    ax.vlines(x, g.ci_lo.clip(lower=1e-8), g.ci_hi, color=SCOL[s], lw=1.5)
    ax.scatter(x, y, s=28, color=SCOL[s], edgecolor="white", linewidth=1, zorder=3, label=SLAB[s])
ax.set_yscale("log"); ax.set_xticks(range(len(TPLOT))); ax.set_xticklabels([TSHORT[t] for t in TPLOT])
ax.set_ylabel("Errors per base (known-negative positions)"); ax.legend(ncol=3, loc="upper right", fontsize=8)
ax.set_title("Background error rate by read tier", loc="left", fontsize=10, color="#191919")
fig.savefig(f"{FIG}/fig1_background_error.png"); plt.close(fig)

# 2. error by substitution class, pooled across samples
pc = cls.groupby(["tier", "cls"])[["errors", "bases"]].sum().reset_index(); pc["rate"] = pc.errors / pc.bases
CL = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]; TT = [t for t in ["raw", "mol", "ssc3", "dup1"] if t in TPLOT]
fig, ax = plt.subplots(figsize=(7.2, 3.4)); w = 0.8 / len(TT)
for i, t in enumerate(TT):
    g = pc[pc.tier == t].set_index("cls").reindex(CL)
    x = np.arange(len(CL)) + (i - (len(TT) - 1) / 2) * w
    ax.bar(x, g.rate.clip(lower=1e-8), width=w - 0.02, color=TCOL[t], label=TSHORT[t], edgecolor="white", linewidth=1)
ax.set_yscale("log"); ax.set_xticks(range(len(CL))); ax.set_xticklabels(CL)
ax.set_ylabel("Errors per base"); ax.legend(ncol=4, loc="upper left", fontsize=8)
ax.set_title("Error by substitution class (all samples pooled)", loc="left", fontsize=10, color="#191919")
fig.savefig(f"{FIG}/fig2_error_by_class.png"); plt.close(fig)

# 3. sensitivity vs expected VAF
SP = [s for s in S if s != "BfIS_25ng"]; TT3 = [t for t in ["raw", "mol", "ssc3", "dup1"] if t in TPLOT]
fig, axs = plt.subplots(1, len(SP), figsize=(2.2 * len(SP) + 0.6, 3.0), sharey=True, squeeze=False); axs = axs[0]
for ax, s in zip(axs, SP):
    for t in TT3:
        g = sb[(sb["sample"] == s) & (sb.tier == t)].sort_values("median_exp_vaf")
        ax.plot(g.median_exp_vaf, g.sensitivity, color=TCOL[t], lw=2, marker="o", ms=4, mec="white", label=TSHORT[t])
    ax.set_xscale("log"); pctx(ax); ax.tick_params(axis="x", labelsize=7); ax.set_title(SLAB[s], loc="left", fontsize=9); ax.set_xlabel("Expected VAF")
    ax.set_ylim(-0.03, 1.03)
axs[0].set_ylabel("Sensitivity (fraction called)"); axs[-1].legend(fontsize=7, loc="lower right")
fig.suptitle("Sensitivity vs expected VAF (known-positive SNVs, binned; caller α=1e-6)", x=0.01, y=1.04, ha="left", fontsize=10)
fig.savefig(f"{FIG}/fig3_sensitivity_vs_vaf.png"); plt.close(fig)

# 3b. observed vs expected VAF (molecule tier)
fig, ax = plt.subplots(figsize=(4.2, 3.8))
for s in SP:
    g = sens[(sens["sample"] == s) & (sens.tier == "mol") & ~sens.in_B & (sens.depth >= 100)]
    ax.scatter(g.exp_vaf, g.obs_vaf.clip(lower=1e-5), s=12, color=SCOL[s], alpha=0.8, edgecolor="white", linewidth=0.5, label=SLAB[s])
lim = [1e-5, 0.5]; ax.plot(lim, lim, color="#999999", lw=1, ls="--")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim); ax.xaxis.set_major_formatter(PCT); ax.yaxis.set_major_formatter(PCT)
ax.set_xlabel("Expected VAF (truth VAF × fraction of A)"); ax.set_ylabel("Observed VAF (molecule consensus)\n0 plotted at 1e-5")
ax.legend(fontsize=7); ax.set_title("Observed vs expected VAF", loc="left", fontsize=10)
fig.savefig(f"{FIG}/fig3b_observed_vs_expected_vaf.png"); plt.close(fig)

# 4. DNA input vs unique coverage
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.2))
for t, ax in zip(["mol", "dup1"], axs):
    g = cov[cov.tier == t]
    for s in S:
        r = g[g["sample"] == s]
        ax.errorbar(r.input_ng, r["median"], yerr=[r["median"] - r.p10, r.p90 - r["median"]], fmt="o", color=SCOL[s],
                    ms=6, mec="white", capsize=0, lw=1.2, label=SLAB[s])
    ef = g[g["sample"].str.startswith("EfIS")].sort_values("input_ng")
    ax.plot(ef.input_ng, ef["median"], color="#999999", lw=1, zorder=0)
    ax.set_xlabel("DNA input (ng)"); ax.set_title(f"{TSHORT[t]}: median unique depth", loc="left", fontsize=9)
    ax.set_xlim(0, 55); ax.set_ylim(bottom=0)
axs[0].set_ylabel("Depth (bars: 10th-90th pct of positions)"); axs[1].legend(fontsize=7, loc="upper left")
fig.savefig(f"{FIG}/fig4_input_vs_unique_coverage.png"); plt.close(fig)

# 5. saturation (on-target molecules): thinning (solid), extrapolation (dashed); validation panel (genome-wide)
satx = rd("saturation_extrapolated.tsv"); fitt = rd("saturation_fit.tsv"); val = rd("saturation_validation_genomewide.tsv")
nval = 1 if len(val) else 0
fig, axs = plt.subplots(1, 2 + nval, figsize=(3.7 * (2 + nval), 3.3))
for col, ax, ttl in [("molecules", axs[0], "On-target unique molecules (M)"), ("duplex_molecules", axs[1], "On-target duplex molecules (M)")]:
    for s_ in S:
        g = sat[sat["sample"] == s_]; gx = satx[satx["sample"] == s_]
        ax.plot(gx.read_pairs / 1e6, gx[col] / 1e6, color=SCOL[s_], lw=1, ls="--")
        ax.plot(g.read_pairs / 1e6, g[col] / 1e6, color=SCOL[s_], lw=2, label=SLAB[s_])
        f = fitt[fitt["sample"] == s_]
        if len(f): ax.scatter([f.full_run_pairs.iloc[0] / 1e6], [f["pred_" + ("molecules" if col == "molecules" else "duplex") + "_full_run"].iloc[0] / 1e6],
                              s=30, marker="D", color=SCOL[s_], edgecolor="white", lw=1, zorder=3)
    ax.axvline(40, color="#999999", lw=1); ax.set_xlabel("Raw read pairs (M)"); ax.set_title(ttl, loc="left", fontsize=9); ax.set_ylim(bottom=0)
axs[0].legend(fontsize=7, loc="lower right")
if nval:
    ax = axs[2]
    for s_, g in val.groupby("sample"):
        ax.plot(g.read_pairs / 1e6, g.thinned_duplex / 1e6, color=SCOL.get(s_, PAL[0]), lw=2, label="Thinning model")
        ax.scatter(g.read_pairs / 1e6, g.real_duplex / 1e6, s=30, facecolor="white", edgecolor=SCOL.get(s_, PAL[0]), lw=1.5, zorder=3, label="Real downsample + regroup")
    ax.set_xlabel("Raw read pairs (M)"); ax.set_title(f"Check: duplex molecules, {SLAB.get(s_, s_)}\n(genome-wide)", loc="left", fontsize=9)
    ax.legend(fontsize=7, loc="lower right"); ax.set_ylim(bottom=0)
fig.text(0.01, -0.08, "Solid: binomial thinning of observed family sizes (0-40M pairs). Dashed: zero-truncated negative-binomial model with strand-loss term.\n"
         "Diamonds: predicted at the full run size. Grey line: 40M pairs processed.", fontsize=7, color="#666666")
fig.savefig(f"{FIG}/fig5_saturation.png"); plt.close(fig)

# 6. LoD model: theoretical P(detect) vs VAF per sample (duplex & molecule tiers) + empirical points
bg = summ["bg"]; ALPHA = 1e-6
def kthr(N, e):
    k = 2
    while stats.binom.sf(k - 1, N, e) >= ALPHA and k < N: k += 1
    return k
TT6 = [t for t in ["mol", "dup1"] if t in TPLOT]
fig, axs = plt.subplots(1, len(TT6), figsize=(3.8 * len(TT6), 3.3), sharey=True, squeeze=False); axs = axs[0]
v = np.geomspace(1e-5, 0.1, 300)
for ax, t in zip(axs, TT6):
    e = np.mean([bg[f"{t}:C>T"], bg[f"{t}:G>A"]])
    for s in SP:
        r = lod[(lod["sample"] == s) & (lod.tier == t)]
        if not len(r): continue
        N = int(r.median_depth.iloc[0]); k = kthr(N, e)
        ax.plot(v, stats.poisson.sf(k - 1, N * (v + e)), color=SCOL[s], lw=2, label=f"{SLAB[s]} (N≈{N:,})")
        g = sb[(sb["sample"] == s) & (sb.tier == t)]
        ax.scatter(g.median_exp_vaf, g.sensitivity, color=SCOL[s], s=22, edgecolor="white", lw=1, zorder=3)
    ax.axhline(0.95, color="#999999", lw=1, ls=":"); ax.set_xscale("log"); ax.xaxis.set_major_formatter(PCT); ax.set_xlabel("VAF"); ax.legend(fontsize=7, loc="upper left")
    ax.set_title(f"{TSHORT[t]}: Poisson model vs observed", loc="left", fontsize=9)
axs[0].set_ylabel("P(detect)")
fig.savefig(f"{FIG}/fig6_lod_model.png"); plt.close(fig)

# 6b. LoD95 vs input for a range of tiers (Ef samples)
fig, ax = plt.subplots(figsize=(4.6, 3.3))
for t in [x for x in ["raw", "mol", "ssc3", "dup1"] if x in TPLOT]:
    g = lod[(lod.tier == t) & lod["sample"].str.startswith("EfIS")].assign(ng=lambda d: d["sample"].map(NG)).sort_values("ng")
    ax.plot(g.ng, g.lod95_vaf_poisson * 100, color=TCOL[t], lw=2, marker="o", ms=5, mec="white", label=TSHORT[t])
ax.set_xlabel("DNA input (ng)"); ax.set_ylabel("Modelled LoD95 (% VAF)"); ax.set_yscale("log")
ax.set_title("Modelled LoD95 vs input (Ef)", loc="left", fontsize=10); ax.legend(fontsize=7)
fig.savefig(f"{FIG}/fig6b_lod95_vs_input.png"); plt.close(fig)
# 7. variant-level LoD95 distribution (site-specific background), molecule & duplex tiers
vl = rd("variant_level_lod.tsv")
TT7 = [t for t in ["mol", "ssc3", "dup1"] if t in vl.tier.unique()]
fig, ax = plt.subplots(figsize=(7.2, 3.4)); w = 0.8 / len(TT7)
for i, t in enumerate(TT7):
    for j, s_ in enumerate(SP):
        g = vl[(vl.tier == t) & (vl["sample"] == s_)].lod95_vaf * 100
        if not len(g): continue
        x = j + (i - (len(TT7) - 1) / 2) * w
        q = g.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).values
        ax.vlines(x, q[0], q[4], color=TCOL[t], lw=1.2); ax.vlines(x, q[1], q[3], color=TCOL[t], lw=5)
        ax.scatter([x], [q[2]], s=26, color="white", edgecolor=TCOL[t], lw=1.5, zorder=3, label=TSHORT[t] if j == 0 else None)
ax.set_xticks(range(len(SP))); ax.set_xticklabels([SLAB[s_] for s_ in SP], fontsize=8); ax.set_yscale("log")
ax.set_ylabel("Per-variant LoD95 (% VAF)"); ax.legend(fontsize=7, loc="upper right")
ax.set_title("Variant-level LoD95 (local unique depth + site-specific background from Bf); bars 10-90th / 25-75th pct", loc="left", fontsize=9)
fig.savefig(f"{FIG}/fig7_variant_level_lod.png"); plt.close(fig)

# 0. internal-standard spike-in illustration (NOTCH1 region, Bf duplex tier, before/after NM filter)
try:
    W = os.environ.get("WORK", f"{L}/work")
    fig, ax = plt.subplots(figsize=(7.2, 2.8))
    for suf, col, lab in [("", "#ec4647", "Duplex, no read filter"), (".f", "#257de0", "Duplex, reads with NM≤2")]:
        d = load_pile(f"{W}/BfIS_25ng/dup1{suf}.pile.tsv.gz")
        d = d[(d.chrom == "chr9") & (d.pos.between(136504600, 136505800)) & d.ref.isin(list(BASES))]
        rc = d[["A", "C", "G", "T"]].to_numpy()[np.arange(len(d)), d.ref.map("ACGT".index).to_numpy()]
        fr_ = (d.dp - rc) / d.dp.clip(lower=1); keep = fr_ > 0
        ax.scatter(d.pos[keep], fr_[keep], s=10, color=col, edgecolor="white", linewidth=0.4, label=lab, zorder=3 if suf else 2)
    ax.set_yscale("log"); ax.ticklabel_format(axis="x", style="plain", useOffset=False); ax.set_xlabel("chr9 position (NOTCH1)"); ax.set_ylabel("Non-reference fraction")
    ax.legend(fontsize=7, loc="upper right"); ax.set_title("Spike-in internal standard: paired base changes every ~50 bp at ~25% (Bf, no sample A)", loc="left", fontsize=9)
    fig.savefig(f"{FIG}/fig0_internal_standard.png"); plt.close(fig)
except Exception as ex:
    print("IS figure skipped:", ex)
print("figures written to", FIG)
