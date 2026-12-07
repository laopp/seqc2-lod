"""Shared helpers for SEQC2 IDT LoD analysis."""
import os, gzip, numpy as np, pandas as pd
from scipy import stats

L = os.environ.get("LOD_HOME", "/home/user/lod")
SAMPLES = ["BfIS_25ng", "DfIS_25ng", "EfIS_10ng", "EfIS_25ng", "EfIS_50ng"]
NG = {"BfIS_25ng": 25, "DfIS_25ng": 25, "EfIS_10ng": 10, "EfIS_25ng": 25, "EfIS_50ng": 50}
FRAC_A = {"BfIS_25ng": 0.0, "DfIS_25ng": 1 / 5, "EfIS_10ng": 1 / 25, "EfIS_25ng": 1 / 25, "EfIS_50ng": 1 / 25}
TIERS = ["raw", "ssc", "ssc3", "mol", "dup1", "dup2"]
TIER_LABEL = {"raw": "Raw reads", "ssc": "UMI dedup (single-strand, ≥1 read)",
              "ssc3": "Single-strand consensus ≥3 reads", "mol": "Molecule consensus (any strand)",
              "dup1": "Duplex (≥1 read each strand)", "dup2": "Duplex (≥2 reads each strand)"}
BASES = "ACGT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def load_pile(path):
    """bcftools query output -> DataFrame chrom,pos,ref,dp,A,C,G,T (fwd+rev counts, overlap-aware)."""
    rows = []
    with gzip.open(path, "rt") as f:
        for line in f:
            c, p, r, alts, ad = line.rstrip("\n").split("\t")[:5]
            r = r[0].upper()
            ad = [int(x) for x in ad.split(",")]
            alleles = [r] + alts.split(",")
            cnt = dict.fromkeys(BASES, 0)
            for a, n in zip(alleles, ad):
                if a in cnt:
                    cnt[a] += n
            rows.append((c, int(p), r, sum(ad), cnt["A"], cnt["C"], cnt["G"], cnt["T"]))
    return pd.DataFrame(rows, columns=["chrom", "pos", "ref", "dp", "A", "C", "G", "T"])


def subst_class(ref, alt):
    """Collapse to pyrimidine-reference 6 classes."""
    if ref in "GA":
        ref, alt = COMP[ref], COMP[alt]
    return f"{ref}>{alt}"


def read_bed(path):
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])


def in_bed(df, bed):
    m = np.zeros(len(df), bool)
    for c, g in bed.groupby("chrom"):
        idx = np.where(df.chrom.values == c)[0]
        if not len(idx):
            continue
        pos0 = df.pos.values[idx] - 1
        s, e = g.start.values, g.end.values
        o = np.argsort(s); s, e = s[o], e[o]
        k = np.searchsorted(s, pos0, side="right") - 1
        ok = (k >= 0) & (pos0 < e[np.clip(k, 0, None)])
        m[idx[ok]] = True
    return m


def read_kp(path=f"{L}/truth/KP_idt.vcf"):
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.split("\t")
        info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
        rows.append(dict(chrom=f[0], pos=int(f[1]), ref=f[3], alt=f[4], type=info.get("TYPE"),
                         cat=info.get("CAT"), vaf_A=float(info["VAF"])))
    return pd.DataFrame(rows)

# total read pairs (spots) in each full SRA run, from SRA metadata (mbases / 302)
FULL_PAIRS = {"BfIS_25ng": 41462e6 / 302, "DfIS_25ng": 42508e6 / 302, "EfIS_10ng": 47554e6 / 302,
              "EfIS_25ng": 45253e6 / 302, "EfIS_50ng": 37115e6 / 302}
SRR = {"BfIS_25ng": "SRR13208862", "DfIS_25ng": "SRR13208828", "EfIS_10ng": "SRR13208792",
       "EfIS_25ng": "SRR13208858", "EfIS_50ng": "SRR13208854"}
