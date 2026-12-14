# Limit of detection for UMI-based ctDNA sequencing (SEQC2)

With UMI molecule consensus, the IDT xGen ctDNA panel detects SNVs at **0.50% VAF from 10 ng,
0.24% from 25 ng and 0.13% from 50 ng** of input with 95% probability (modelled LoD95).
The limit is set mostly by how many unique molecules are recovered, not by background error.
The main analysis is built from **raw FASTQ files** of the SEQC2 Oncopanel liquid biopsy study
(lab ST04, library LIB1, first 40M read pairs per sample).

On the **same libraries**, the vendor pipeline's VCF calls reach a much higher limit (LoD95 about 2–5% VAF
across all labs). At 50 ng it found 7 of 40 SNVs at 0.1–0.2% VAF, while UMI re-calling from FASTQ found 36.
The limit in the vendor results comes from the calling pipeline, not the chemistry. See
[Vendor VCFs vs FASTQ](#vendor-vcfs-vs-fastq-idt).

This repo holds two analyses of the same study:

| Folder | Input | Scope |
|---|---|---|
| [`code/`](code), [`results/`](results), [`figures/`](figures) | Raw FASTQ (SRA), IDT panel | Error by read tier, UMI saturation, Poisson LoD model |
| [`vcf/`](vcf) ([figures](vcf/README.md#figures)) | Vendor VCFs, 5 assays (BRP, IDT, ILM, ROC, TFS) | Sensitivity, LoD95, repeatability, cross-panel, FP classifier, MRD |
| [`compare/`](compare) | Both | IDT vendor calls vs FASTQ re-calls on the same libraries |
| [`common/`](common) | | Shared truth, BED and plot-style helpers |

![Modelled LoD95 vs DNA input](figures/fig6b_lod95_vs_input.png)

## Summary

| Question | Result |
|---|---|
| Background error | Errors per base at known-negative sites: raw 4.4e-4, UMI dedup 1.1e-4, molecule consensus 8e-5, duplex 3e-5. The spike-in internal standard must be filtered first, or duplex error looks 8× higher. |
| Sensitivity | Every SNV at ≥0.4% expected VAF was detected at all inputs. At 0.1–0.2% VAF: 24% (10 ng), 73% (25 ng), 90% (50 ng). |
| Input vs coverage | Unique-molecule depth 1,671 / 4,001 / 8,162 at 10 / 25 / 50 ng: a steady ~54% conversion of genome equivalents. |
| Saturation | At 40M pairs, 99.6% / 97.6% / 88.6% of molecules recovered at 10 / 25 / 50 ng. The full 50 ng run would add ~43% more duplexes. |
| Error suppression | Molecule consensus cuts error ~5.5× vs raw reads, duplex ~15×. Duplex still has a worse LoD because it halves usable depth. |
| LoD model | A Poisson sampling model at each variant's local depth reproduces the observed hit rates. Per-variant LoD95 (median): 0.49 / 0.24 / 0.13% (molecule), 0.68 / 0.34 / 0.22% (duplex). |

## Data

Five runs from SRA study SRP296025 (IDT xGen NSCLC ctDNA panel, NovaSeq 2×151).
Sample A is a pool of 10 cancer cell lines, sample B a normal cell line; both carry an
internal-standard (IS) spike-in.

| Sample | SRA run | Input | Fraction of A |
|---|---|---|---|
| BfIS | SRR13208862 | 25 ng | 0% (used as panel of normals) |
| DfIS | SRR13208828 | 25 ng | 20% |
| EfIS | SRR13208792 | 10 ng | 4% |
| EfIS | SRR13208858 | 25 ng | 4% |
| EfIS | SRR13208854 | 50 ng | 4% |

- **Panel:** IDT2 targets lifted from hg19 to hg38 (476 targets, 111 kb).
- **Truth:** SEQC2 known positives and known negatives. 98 informative SNVs after removing 25 also present in B;
  39 kb of known-negative positions for error and specificity.
- **Expected VAF** = truth VAF × fraction of A. The fitted fraction matched the design
  (Df 21.3% vs 20%, Ef 4.0–4.4% vs 4%).

## Pipeline

1. Stream the first 40M read pairs from SRA (`fastq-dump -X`).
2. Extract 3-bp UMIs (read structure 3M2S146T on both reads).
3. Align with `bwa mem`, keep proper pairs.
4. Group by UMI with `fgbio GroupReadsByUmi -s paired`.
5. Call single-strand and duplex consensus with fgbio, then realign.
6. Drop spike-in molecules (NM > 2) and mask 334 noisy known-negative sites learned from Bf.
7. Pile up every panel position per tier with `bcftools mpileup`.
8. Call variants with a one-sided binomial test against the tier's background rate (p < 1e-6, ≥2 alt reads).

<details>
<summary>Read tiers compared</summary>

| Tier | Definition |
|---|---|
| Raw | All aligned reads, PCR duplicates included |
| Dedup SS | Single-strand consensus, ≥1 read per family (UMI deduplication) |
| SSC ≥3 | Single-strand consensus from ≥3 reads |
| Molecule | One consensus per molecule from either or both strands |
| Duplex ≥1+1 | Both strands seen, ≥1 read each |
| Duplex ≥2+2 | Both strands seen, ≥2 reads each |

</details>

## Results

### 1. Background error

Raw error is ~4.4e-4 per base and flat across samples once spike-in molecules are removed.
Left in, IS molecules created 54 known-negative sites at >1% in Bf duplex and inflated duplex error
to 3.5e-4. The NM ≤ 2 filter plus site mask brings it to 3.1e-5.

![Background error by tier](figures/fig1_background_error.png)

<details>
<summary>Error per base by tier and sample</summary>

| Tier | Bf 25 | Df 25 | Ef 10 | Ef 25 | Ef 50 |
|---|---|---|---|---|---|
| Raw | 4.8e-4 | 4.2e-4 | 4.4e-4 | 4.5e-4 | 4.4e-4 |
| Dedup SS | 1.2e-4 | 1.1e-4 | 1.0e-4 | 1.2e-4 | 1.4e-4 |
| SSC ≥3 | 1.0e-4 | 9.5e-5 | 9.1e-5 | 1.0e-4 | 1.1e-4 |
| Molecule | 8.2e-5 | 7.5e-5 | 7.6e-5 | 8.1e-5 | 9.9e-5 |
| Duplex ≥1+1 | 3.1e-5 | 2.6e-5 | 3.1e-5 | 3.3e-5 | 3.0e-5 |
| Duplex ≥2+2 | 3.0e-5 | 2.6e-5 | 3.0e-5 | 3.1e-5 | 2.9e-5 |

Full table: [`results/background_error.tsv`](results/background_error.tsv).
IS effect: [`results/internal_standard_effect.tsv`](results/internal_standard_effect.tsv), [fig0](figures/fig0_internal_standard.png).
</details>

### 2. Sensitivity

Detection is complete at ≥0.4% expected VAF and drops below that, faster at lower input.
In Df (expected VAF 0.36–20%), 97 of 98 SNVs were found; the miss is a U2AF1 site in a region falsely
duplicated in GRCh38, a reference artefact rather than an assay limit.
Raw reads appear to detect 90–98% but give thousands of false positives, so they are not usable without UMIs.

![Sensitivity vs VAF](figures/fig3_sensitivity_vs_vaf.png)

<details>
<summary>Detected / tested, molecule tier, and false positives</summary>

| Expected VAF | Ef 10 ng | Ef 25 ng | Ef 50 ng |
|---|---|---|---|
| <0.1% | 0 / 2 | 2 / 2 | 2 / 2 |
| 0.1–0.2% | 12 / 51 (24%) | 37 / 51 (73%) | 46 / 51 (90%) |
| 0.2–0.4% | 16 / 28 (57%) | 26 / 28 (93%) | 27 / 28 (96%) |
| 0.4–0.8% | 12 / 12 | 12 / 12 | 12 / 12 |
| ≥0.8% | 5 / 5 | 5 / 5 | 5 / 5 |

False positives over 116,421 known-negative tests:

| Tier | Bf | Df | Ef 10 | Ef 25 | Ef 50 |
|---|---|---|---|---|---|
| Raw | 7,151 | 5,952 | 8,101 | 6,838 | 4,482 |
| Molecule | 28 | 50 | 26 | 85 | 200 |
| Duplex ≥1+1 | 27 | 18 | 15 | 44 | 78 |

A site-specific background from Bf cuts molecule-tier false positives 2–5× (Ef 50 ng: 200 → 93).
Tables: [`sensitivity_by_vaf_bin.tsv`](results/sensitivity_by_vaf_bin.tsv),
[`false_positives_known_negatives.tsv`](results/false_positives_known_negatives.tsv),
[`false_positives_site_specific.tsv`](results/false_positives_site_specific.tsv).
</details>

### 3. Input, coverage and saturation

Unique-molecule depth scales linearly with input at ~54% conversion. Only about half of molecules
are duplex-capable, which caps duplex depth at ~0.5× molecule depth. The 10 and 25 ng libraries are
saturated at 40M pairs; the 50 ng library is not (89% of molecules, 65% of duplexes recovered).
Molecule recovery plateaus at ~4–5 reads per strand family; duplex needs about twice that.

<details>
<summary>Coverage and saturation by sample</summary>

| Sample | Genome equiv. | Molecule depth | Conversion | Duplex depth | Molecules recovered | Duplexes recovered | Full-run duplex gain |
|---|---|---|---|---|---|---|---|
| Ef 10 ng | 3,030 | 1,671 | 55% | 870 | 99.6% | 98% | +2% |
| Ef 25 ng | 7,576 | 4,001 | 53% | 2,069 | 97.6% | 90% | +10% |
| Df 25 ng | 7,576 | 4,015 | 53% | 1,967 | 97.5% | 91% | +10% |
| Bf 25 ng | 7,576 | 4,420 | 58% | 2,163 | 91% | 63% | +37% |
| Ef 50 ng | 15,152 | 8,162 | 54% | 3,173 | 89% | 65% | +43% |

Saturation uses binomial thinning of on-target strand families plus a zero-truncated negative binomial
extrapolation; real downsampling of Ef 25 ng matched within 0.3%.
Figures: [fig4](figures/fig4_input_vs_unique_coverage.png), [fig5](figures/fig5_saturation.png).
Tables: [`coverage_vs_input.tsv`](results/coverage_vs_input.tsv), [`saturation_fit.tsv`](results/saturation_fit.tsv).
</details>

### 4. Error suppression vs depth

Duplex cuts error 2.6× relative to molecule consensus but halves depth. At these error levels Poisson
sampling of mutant molecules dominates, so the molecule tier gives the better LoD and duplex mainly buys
specificity (2–3× fewer false positives). Duplex keeps a residual ~1.4e-5 for C>A, C>T and T>C,
consistent with DNA damage copied into both strands. SSC ≥3 was no cleaner than molecule consensus.

<details>
<summary>Error by substitution class (pooled)</summary>

| Class | Raw | Molecule | SSC ≥3 | Duplex ≥1+1 |
|---|---|---|---|---|
| C>A | 1.9e-4 | 3.8e-5 | 4.6e-5 | 1.4e-5 |
| C>G | 9.3e-5 | 8.0e-6 | 7.2e-6 | 5.0e-6 |
| C>T | 2.3e-4 | 4.9e-5 | 6.0e-5 | 1.3e-5 |
| T>A | 2.4e-4 | 3.0e-5 | 4.1e-5 | 6.6e-6 |
| T>C | 1.6e-4 | 3.8e-5 | 3.9e-5 | 1.5e-5 |
| T>G | 5.3e-5 | 1.0e-5 | 9.3e-6 | 6.5e-6 |

The duplex floor (3e-5) is above the 1e-6 to 1e-5 often quoted. Likely causes: short 3-bp UMIs
(collision risk), residual spike-in molecules, and no fragment-end clipping.
Figure: [fig2](figures/fig2_error_by_class.png). Table: [`background_error_by_class.tsv`](results/background_error_by_class.tsv).
</details>

### 5. LoD model

A variant is detected when enough mutant molecules are sampled to clear the error-based threshold k.
LoD95 is the VAF where P(detect) = 0.95 at unique depth N; it roughly halves for each doubling of input.
Per-variant LoD varies ~1.5× between the 10th and 90th percentile, mostly from capture-depth variation.

| Sample | Tier | Median depth N | k | LoD95 (model) | LoD95 (logistic fit) | Per-variant LoD95, median (10–90th pct) |
|---|---|---|---|---|---|---|
| Ef 10 ng | Molecule | 1,844 | 5 | 0.50% | 0.53% | 0.49% (0.43–0.63%) |
| Ef 10 ng | Duplex | 928 | 3 | 0.68% | 0.65% | 0.68% (0.63–0.92%) |
| Ef 25 ng | Molecule | 4,389 | 6 | 0.24% | 0.36% | 0.24% (0.21–0.30%) |
| Ef 25 ng | Duplex | 2,240 | 4 | 0.35% | 0.52% | 0.34% (0.31–0.45%) |
| Ef 50 ng | Molecule | 9,016 | 7 | 0.13% | 0.21% | 0.13% (0.11–0.17%) |
| Ef 50 ng | Duplex | 3,582 | 4 | 0.22% | 0.32% | 0.22% (0.19–0.30%) |

<details>
<summary>Notes on the model</summary>

The logistic fit runs higher at 25 and 50 ng because it pools variants at different local depths
and noisier sites, and the 0.1–0.2% bin dominates it. Duplex would win only if its error reached ~1e-6,
where k = 2–3 at any depth. For MRD, aggregating 20–50 tracked sites at ~9,000 molecules each could
push the detectable tumour fraction toward 1e-4; that is a projection these data do not test.
Figures: [fig6](figures/fig6_lod_model.png), [fig7](figures/fig7_variant_level_lod.png).
Tables: [`lod_estimates.tsv`](results/lod_estimates.tsv), [`variant_level_lod.tsv`](results/variant_level_lod.tsv).
</details>

## Vendor VCFs vs FASTQ (IDT)

The vendor VCFs include the exact libraries re-processed here (ST04 LIB1 for DfIS 25 ng and EfIS 10/25/50 ng).
[`compare/idt_vendor_vs_fastq.py`](compare/idt_vendor_vs_fastq.py) matches the hg19 truth used for the VCFs to
the hg38 truth used here (86 of 104 variants match uniquely) and compares per-variant calls (molecule tier).

![IDT vendor VCF vs FASTQ](compare/idt_vendor_vs_fastq.png)

| Expected VAF | Ef 10 ng FASTQ / vendor | Ef 25 ng FASTQ / vendor | Ef 50 ng FASTQ / vendor |
|---|---|---|---|
| <0.1% | 0 / 0 of 2 | 2 / 0 of 2 | 2 / 0 of 2 |
| 0.1–0.2% | 8 / 8 of 40 | 29 / 13 of 40 | 36 / 7 of 40 |
| 0.2–0.4% | 14 / 15 of 24 | 22 / 19 of 24 | 23 / 16 of 24 |
| 0.4–0.8% | 11 / 10 of 11 | 11 / 9 of 11 | 11 / 6 of 11 |
| ≥0.8% | 5 / 4 of 5 | 5 / 5 of 5 | 5 / 4 of 5 |

Over all 328 variant-library tests, 171 were called by both, 94 by FASTQ only and 8 by the vendor only.
The vendor pipeline also misses 14 of 63 variants at ≥0.8% in Df, and it gets worse from 25 to 50 ng, so
its filters, not molecule counts, set its limit. Across all labs and replicates, the vendor-VCF LoD95
(logistic fit) is 5.2% / 1.9% / 2.0% at 10 / 25 / 50 ng, against 0.50% / 0.24% / 0.13% modelled here.

| Input | Vendor sensitivity (all labs) | Vendor LoD95 (logistic) | FASTQ molecule depth | FASTQ LoD95 (model) |
|---|---|---|---|---|
| 10 ng | 25% | 5.2% | 1,844 | 0.50% |
| 25 ng | 48% | 1.9% | 4,389 | 0.24% |
| 50 ng | 48% | 2.0% | 9,016 | 0.13% |

The truth sets differ slightly: the VCF analysis uses hg19 targets and drops sites where B is above 20% VAF
(104 IDT variants, 100 SNVs); the FASTQ analysis uses hg38 targets and drops 25 SNVs also seen in B (98 SNVs).
Tables: [`idt_detection_same_library.tsv`](compare/idt_detection_same_library.tsv),
[`idt_lod95_comparison.tsv`](compare/idt_lod95_comparison.tsv).

## Caveats

- **One library per condition**, so no replicate or between-lab variance.
- **First 40M read pairs** (~30% of each run, flowcell order); this matters only for Bf and Ef 50 ng.
- **Spike-in removal is empirical** (NM filter + site mask), not the IS reference genome.
- **SNVs only**; the 4 indels and 2 MNVs in the panel were not evaluated.
- **One pooled background per tier** in the main caller; not tuned against an independent negative replicate.

## Next steps

- Run all 15 IDT libraries for replicate-based LoD and lab-to-lab spread.
- Clip fragment ends and test longer UMI matching to lower the duplex floor.
- Model tumour-informed multi-site MRD on the per-variant LoDs.

## Rerunning the analysis

You need a Linux machine; fgbio runs with a 6 GB Java heap. Large intermediates (BAMs, pileups)
are written under `$LOD_HOME/work`, outside the repo.

```bash
# 1. Tools
conda env create -f environment.yml
export BIO_ENV=$(conda info --base)/envs/bio

# 2. Working folder with reference and truth files
export LOD_HOME=/path/to/lod
mkdir -p $LOD_HOME/{ref,truth,work,results,figures,logs}
#   $LOD_HOME/ref/Homo_sapiens_assembly38.fasta  (GATK hg38, bwa-indexed, with .fai)
#   $LOD_HOME/truth/IDT2_hg38.merged.bed         (IDT panel targets)
#   $LOD_HOME/truth/IDT2_hg38.pad300.bed         (targets padded by 300 bp)
#   $LOD_HOME/truth/KP_idt.vcf                   (SEQC2 known positives)
#   $LOD_HOME/truth/KN_idt.bed                   (SEQC2 known negatives)

# 3. Process all five runs (streams reads from SRA; N sets read pairs per run)
N=40000000 code/run_all.sh > $LOD_HOME/logs/run_all.log 2>&1

# 4. Tables and figures
OUT=$LOD_HOME/results python3 code/analyze.py
OUT=$LOD_HOME/results FIG=$LOD_HOME/figures python3 code/make_figures.py
```

`code/bfis_raw.sh` and `code/bfis_fix.sh` are one-off fixes. They rebuild the filtered pileups
for BfIS_25ng, which was processed before the internal-standard filter was added.
`code/sra_meta.py` and `code/sra_meta2.py` look up run metadata for the study.

## Repository layout

```
code/      FASTQ pipeline and analysis scripts
results/   FASTQ output tables (TSV) and summary.json
figures/   FASTQ output figures (PNG)
vcf/       vendor VCF analysis: code/, figures/, tables/ (see vcf/README.md)
compare/   IDT vendor VCF vs FASTQ comparison
common/    shared helpers (truth files, BED intervals, plot style)
```

The FASTQ code still uses its own helpers in `code/lodlib.py`; moving it onto `common/` needs a rerun of the
pipeline to confirm nothing changes.

## References

- Gong et al. 2022, *Scientific Data*: SEQC2 liquid biopsy dataset.
- Jones et al. 2021, *Genome Biology*: reference samples and truth set.
- SEQC2 truth files on figshare (13511829).
