#!/usr/bin/env python3
"""IDT: vendor-pipeline calls (VCF) vs FASTQ UMI re-calling, on the same SEQC2 libraries.

The FASTQ analysis (code/) re-processed lab ST04, library LIB1 of BfIS/DfIS/EfIS from SRA. The vendor VCFs
(vcf/) include those same libraries. This script matches the two truth sets (hg19 vs hg38 known positives),
then compares per-variant detection in the shared libraries and the LoD95 estimates of the two analyses.

Inputs:  results/sensitivity_per_variant.tsv, results/lod_estimates.tsv            (FASTQ analysis)
         vcf/tables/lod95.csv, vcf/tables/molecular_model.csv, vcf/tables/truth_ref.csv
         $SEQC2_VCF_WORK/calls.csv.gz  (from vcf/code/parse.py)                     (VCF analysis)
         $SEQC2_VCF_DATA/reference/KnownPositives_hg19ToHg38.vcf.gz
Outputs: compare/idt_detection_same_library.tsv, compare/idt_lod95_comparison.tsv
"""
import os, sys
import numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, 'vcf', 'code'))
from common.seqc2 import load_known_positives
import core  # VCF loader, call definition, paths

OUT = os.path.dirname(os.path.abspath(__file__))
TIER = 'mol'  # FASTQ tier used in the README headline

# ---- match hg19 (VCF truth) to hg38 (FASTQ truth) known positives: same chrom/ref/alt/VAF, unique match
t19 = pd.read_csv(os.path.join(ROOT, 'vcf/tables/truth_ref.csv')); t19 = t19[t19.assay == 'IDT']
k38 = load_known_positives(core.REF + 'KnownPositives_hg19ToHg38.vcf.gz')
k38['v'] = k38.vafA.round(5); t19 = t19.assign(v=t19.vafA.round(5))
m = t19.merge(k38[['chrom', 'pos', 'ref', 'alt', 'v']], on=['chrom', 'ref', 'alt', 'v'], suffixes=('', '_38'))
m = m.groupby('key').filter(lambda g: len(g) == 1)
pairs = m[['key', 'chrom', 'pos', 'pos_38', 'ref', 'alt', 'vafA', 'vtype']]

# ---- FASTQ per-variant calls in the shared libraries
fq = pd.read_csv(os.path.join(ROOT, 'results/sensitivity_per_variant.tsv'), sep='\t')
fq = fq[(fq.tier == TIER) & ~fq.in_B]
fq = fq.rename(columns={'pos': 'pos_38', 'called': 'fastq_called', 'depth': 'fastq_depth'})

# ---- vendor calls in the same libraries (lab ST04, LIB1)
df = core.load()
v = df[(df.assay == 'IDT') & (df.site == 'ST04') & (df.rep == 1) & df.call]
v = v.assign(sample=v['sample'] + '_' + v.ng.astype(str) + 'ng')[['sample', 'key', 'vaf', 'dp']]

rows = []
for s in ['DfIS_25ng', 'EfIS_10ng', 'EfIS_25ng', 'EfIS_50ng']:
    f = fq[fq['sample'] == s].merge(pairs, on=['chrom', 'pos_38', 'ref', 'alt'])
    f = f.merge(v[v['sample'] == s], on=['sample', 'key'], how='left')
    f['vendor_called'] = f.vaf.notna()
    rows.append(f[['sample', 'key', 'chrom', 'pos', 'pos_38', 'ref', 'alt', 'exp_vaf', 'fastq_depth',
                   'fastq_called', 'vendor_called', 'vaf', 'dp']].rename(columns={'vaf': 'vendor_vaf', 'dp': 'vendor_dp'}))
det = pd.concat(rows)
det.to_csv(os.path.join(OUT, 'idt_detection_same_library.tsv'), sep='\t', index=False)

bins = [0, 0.001, 0.002, 0.004, 0.008, 1]
lab = ['<0.1%', '0.1-0.2%', '0.2-0.4%', '0.4-0.8%', '>=0.8%']
det['bin'] = pd.cut(det.exp_vaf, bins, labels=lab, right=False)
summ = det.groupby(['sample', 'bin'], observed=True).agg(n=('key', 'size'), fastq=('fastq_called', 'sum'),
                                                           vendor=('vendor_called', 'sum'))
print(f'{len(pairs)} of {len(t19)} IDT hg19 truth variants matched uniquely to hg38')
print(summ.to_string())
print('\nCalled by vendor only:', int((det.vendor_called & ~det.fastq_called).sum()),
      '| FASTQ only:', int((~det.vendor_called & det.fastq_called).sum()),
      '| both:', int((det.vendor_called & det.fastq_called).sum()), '| tested:', len(det))
print('Median vendor depth vs FASTQ molecule depth:',
      det.groupby('sample').agg(vendor_dp=('vendor_dp', 'median'), fastq_depth=('fastq_depth', 'median')).to_string())

# ---- LoD95: vendor VCFs (all labs/replicates) vs FASTQ (ST04 LIB1)
l1 = pd.read_csv(os.path.join(ROOT, 'vcf/tables/lod95.csv')); l1 = l1[l1.assay == 'IDT']
mm = pd.read_csv(os.path.join(ROOT, 'vcf/tables/molecular_model.csv')); mm = mm[mm.assay == 'IDT']
l2 = pd.read_csv(os.path.join(ROOT, 'results/lod_estimates.tsv'), sep='\t'); l2 = l2[l2.tier == TIER]
lod = l1[['cond', 'n_var', 'sens', 'LoD95_logit']].merge(mm[['cond', 'N_eff', 'LoD95_binom']], on='cond') \
    .merge(l2[['sample', 'median_depth', 'lod95_vaf_poisson', 'lod95_vaf_empirical']], left_on='cond', right_on='sample')
lod = lod.drop(columns='sample').rename(columns={
    'n_var': 'vcf_n_variants', 'sens': 'vcf_sensitivity', 'LoD95_logit': 'vcf_lod95_logit', 'N_eff': 'vcf_effective_depth',
    'LoD95_binom': 'vcf_lod95_sampling', 'median_depth': 'fastq_molecule_depth', 'lod95_vaf_poisson': 'fastq_lod95_model',
    'lod95_vaf_empirical': 'fastq_lod95_logit'})
lod.to_csv(os.path.join(OUT, 'idt_lod95_comparison.tsv'), sep='\t', index=False)
print(lod.round(4).to_string(index=False))

# ---- figure: same-library detection by VAF bin, and LoD95 vs input
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from common.seqc2 import apply_style, PALETTE
apply_style()
fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), gridspec_kw={'width_ratios': [1.6, 1]})
ax = axs[0]; ef = summ.reset_index(); ef = ef[ef['sample'].str.startswith('EfIS')]
xs = np.arange(len(lab)); w = 0.13
for i, s in enumerate(['EfIS_10ng', 'EfIS_25ng', 'EfIS_50ng']):
    g = ef[ef['sample'] == s].set_index('bin').reindex(lab)
    ng = s.split('_')[1].replace('ng', ' ng')
    ax.bar(xs + (i - 1) * 2 * w - w / 2, g.fastq / g.n, w, color=PALETTE[i], label=f'{ng} FASTQ')
    ax.bar(xs + (i - 1) * 2 * w + w / 2, g.vendor / g.n, w, color=PALETTE[i], alpha=0.35, label=f'{ng} vendor')
ax.set_xticks(xs, lab); ax.set_xlabel('Expected VAF'); ax.set_ylabel('Fraction detected'); ax.set_ylim(0, 1.05)
ax.set_title('Same libraries (ST04 LIB1), Ef: FASTQ re-call vs vendor VCF', loc='left', fontsize=9)
ax.legend(ncol=3, fontsize=7, loc='upper left', bbox_to_anchor=(0, -0.18))
ax = axs[1]; ng = lod.cond.str.extract(r'_(\d+)ng')[0].astype(int)
ax.plot(ng, lod.vcf_lod95_logit * 100, 'o-', color=PALETTE[1], label='Vendor VCF, all labs (logistic)')
ax.plot(ng, lod.fastq_lod95_model * 100, 'o-', color=PALETTE[0], label='FASTQ molecule tier (model)')
for x, a, b in zip(ng, lod.vcf_lod95_logit, lod.fastq_lod95_model):
    ax.annotate(f'{a*100:.1f}%', (x, a * 100), textcoords='offset points', xytext=(4, 4), fontsize=7)
    ax.annotate(f'{b*100:.2f}%', (x, b * 100), textcoords='offset points', xytext=(4, -10), fontsize=7)
ax.set_xscale('log'); ax.set_yscale('log')
from matplotlib.ticker import NullFormatter, NullLocator
ax.xaxis.set_minor_locator(NullLocator()); ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xticks([10, 25, 50], ['10', '25', '50']); ax.set_yticks([0.1, 0.2, 0.5, 1, 2, 5], ['0.1', '0.2', '0.5', '1', '2', '5'])
ax.set_xlabel('DNA input (ng)'); ax.set_ylabel('LoD95 VAF (%)'); ax.set_title('IDT LoD95 vs input', loc='left', fontsize=9)
ax.legend(fontsize=7, loc='upper left', bbox_to_anchor=(0, -0.18))
fig.savefig(os.path.join(OUT, 'idt_vendor_vs_fastq.png'))
