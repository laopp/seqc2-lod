"""Shared SEQC2 liquid biopsy helpers used by both the FASTQ (code/) and VCF (vcf/code/) analyses.

Truth files: SEQC2 known positives (VCF) and known negatives (BED), Jones et al. 2021, figshare 13511829.
"""
import gzip
import numpy as np
import pandas as pd

# Design of the SEQC2 LBx samples: fraction of Sample A (10 cancer cell lines) in each mixture.
FRAC_A = {'A': 1.0, 'B': 0.0, 'D': 0.20, 'E': 0.04, 'F': 0.008}
GE_PER_NG = 303  # haploid genome equivalents per ng of human DNA (3.3 pg per haploid genome)

COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def subst_class(ref, alt):
    """Pyrimidine-reference substitution class (C>A ... T>G); 'MNV' or 'indel' for non-SNVs."""
    if len(ref) != 1 or len(alt) != 1:
        return 'indel' if len(ref) != len(alt) else 'MNV'
    if ref in 'GA':
        ref, alt = COMP[ref], COMP[alt]
    return f'{ref}>{alt}'


def _open(path):
    return gzip.open(path, 'rt') if str(path).endswith('.gz') else open(path)


def read_bed(path, merge=True):
    """BED (plain or .gz) -> DataFrame chrom,start,end with 'chr' prefix; overlapping intervals merged."""
    rows = []
    with _open(path) as f:
        for line in f:
            if line.startswith(('track', '#', 'browser')) or not line.strip():
                continue
            t = line.split('\t')
            rows.append((t[0] if t[0].startswith('chr') else 'chr' + t[0], int(t[1]), int(t[2])))
    b = pd.DataFrame(rows, columns=['chrom', 'start', 'end']).sort_values(['chrom', 'start'])
    if not merge:
        return b.reset_index(drop=True)
    out = []
    for c, g in b.groupby('chrom'):
        cs = ce = None
        for s, e in zip(g.start, g.end):
            if cs is None:
                cs, ce = s, e
            elif s <= ce:
                ce = max(ce, e)
            else:
                out.append((c, cs, ce)); cs, ce = s, e
        out.append((c, cs, ce))
    return pd.DataFrame(out, columns=['chrom', 'start', 'end'])


def in_bed(chrom, pos, bed, pad=0):
    """Boolean mask: 1-based positions inside a merged BED (0-based half-open), optionally padded."""
    chrom = np.asarray(chrom); pos = np.asarray(pos)
    res = np.zeros(len(pos), bool)
    for c, g in bed.groupby('chrom'):
        idx = np.where(chrom == c)[0]
        if not len(idx):
            continue
        s = g.start.values - pad; e = g.end.values + pad; p = pos[idx] - 1
        k = np.searchsorted(s, p, side='right') - 1
        res[idx] = (k >= 0) & (p < e[np.clip(k, 0, None)])
    return res


def load_known_positives(path):
    """SEQC2 KnownPositives VCF -> chrom,pos,ref,alt,vafA,ktype,cat,homopolymer,key."""
    rows = []
    with _open(path) as f:
        for line in f:
            if line.startswith('#'):
                continue
            t = line.rstrip().split('\t')
            inf = dict(kv.split('=', 1) for kv in t[7].split(';') if '=' in kv)
            rows.append((t[0], int(t[1]), t[3], t[4], float(inf['VAF']), inf.get('TYPE'), inf.get('CAT'),
                         inf.get('Homopolymer')))
    k = pd.DataFrame(rows, columns=['chrom', 'pos', 'ref', 'alt', 'vafA', 'ktype', 'cat', 'homopolymer'])
    k['key'] = k.chrom + ':' + k.pos.astype(str) + ':' + k.ref + '>' + k.alt
    return k


# ---- plotting ----
PALETTE = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
ASSAY_COLOR = {'BRP': PALETTE[0], 'IDT': PALETTE[1], 'ROC': PALETTE[2], 'TFS': PALETTE[3], 'ILM': PALETTE[4]}


def apply_style(font_size=9, dpi=150):
    """Matplotlib style shared by all figures in the repo."""
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        'font.size': font_size, 'axes.spines.top': False, 'axes.spines.right': False,
        'axes.edgecolor': '#999999', 'axes.labelcolor': '#191919', 'xtick.color': '#666666',
        'ytick.color': '#666666', 'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6,
        'axes.axisbelow': True, 'lines.linewidth': 2, 'lines.markersize': 6, 'legend.frameon': False,
        'figure.dpi': dpi, 'savefig.bbox': 'tight'})
