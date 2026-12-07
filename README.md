# Limit of detection for UMI-based ctDNA sequencing (SEQC2)

How low a variant allele fraction (VAF) can a UMI-based liquid biopsy assay detect reliably,
and how does that depend on DNA input and on the error-correction strategy?
This project answers that from **raw FASTQ files** of the FDA-led SEQC2 Oncopanel study
(IDT xGen ctDNA panel, site ST04), building the full pipeline from alignment and UMI consensus
to an empirical and model-based LoD95.

![Modelled LoD95 vs DNA input](figures/fig6b_lod95_vs_input.png)

## Key results

- **LoD95 scales with input.** With molecule-level consensus, the modelled LoD95 is
  **0.50% VAF at 10 ng, 0.24% at 25 ng and 0.13% at 50 ng** (`results/lod_estimates.tsv`).
- **Consensus calling removes most sequencing error.** Background error at known-negative
  positions falls from about 4–5 × 10⁻⁴ per base in raw reads to about 3 × 10⁻⁵ with duplex
  consensus, roughly a 15-fold reduction (`figures/fig1_background_error.png`).
- **At these inputs, LoD is limited by unique molecules, not by error.** Duplex reads have the lowest
  error but only about half the unique depth of molecule consensus, so their LoD95 is higher.
  Unique coverage is measured against genome equivalents in `results/coverage_vs_input.tsv`.
- **Raw-read LoD is optimistic.** Raw depth exceeds the number of input genome equivalents
  (about 38,000× reads against about 7,600 genomes at 25 ng), so PCR duplicates are not independent
  evidence. The raw-tier curve is shown for reference only.

## Data

Five runs from SRA study SRP296025 (library LIB1), each downsampled to 40M read pairs.
Ef and Df are dilutions of the SEQC2 reference sample A into background sample B.

| Sample | SRA run | Input | Fraction of sample A |
|---|---|---|---|
| BfIS_25ng | SRR13208862 | 25 ng | 0% (background, used as a panel of normals) |
| DfIS_25ng | SRR13208828 | 25 ng | 20% |
| EfIS_10ng | SRR13208792 | 10 ng | 4% |
| EfIS_25ng | SRR13208858 | 25 ng | 4% |
| EfIS_50ng | SRR13208854 | 50 ng | 4% |

Truth sets are the SEQC2 known-positive (KP) and known-negative (KN) calls for the IDT panel.

## Methods

1. **UMI-aware processing** (`code/process_run.sh`). UMIs are extracted from the read structure
   (3M2S146T on both reads, `code/umi_extract.py`). Reads are aligned with bwa mem and grouped by UMI
   with fgbio. fgbio then builds single-strand and duplex consensus reads, which are realigned.
   Spike-in internal-standard molecules are removed with an edit-distance filter (NM ≤ 2).
2. **Read tiers.** Every analysis is repeated for raw reads, deduplicated single-strand reads,
   single-strand consensus with ≥3 reads, molecule consensus, and duplex with ≥1 or ≥2 reads per strand.
3. **Background error** at known-negative positions, overall and by substitution class.
4. **Sensitivity** for known-positive SNVs against expected VAF (truth VAF × fraction of sample A).
   The sample A fraction is also fitted from the data as a check on the nominal dilution.
5. **Library saturation** from in-silico thinning, real subsampling of EfIS_25ng, and a
   zero-truncated negative binomial extrapolation.
6. **LoD model.** Two estimates per sample and tier. The *empirical* LoD95 comes from a logistic
   fit of detection against log10 expected VAF. The *modelled* LoD95 sets a binomial calling
   threshold from the C>T background rate (false-positive probability 10⁻⁶ per site), then finds
   the VAF detected with 95% probability under Poisson sampling at the median unique depth.
   A variant-level LoD uses each site's local depth and its site-specific background from the
   B sample, shrunk towards the class rate.

## Figures

| Figure | Shows |
|---|---|
| [fig0](figures/fig0_internal_standard.png) | Effect of the internal-standard filter |
| [fig1](figures/fig1_background_error.png) | Background error by read tier |
| [fig2](figures/fig2_error_by_class.png) | Error by substitution class |
| [fig3](figures/fig3_sensitivity_vs_vaf.png) | Sensitivity against VAF |
| [fig3b](figures/fig3b_observed_vs_expected_vaf.png) | Observed against expected VAF |
| [fig4](figures/fig4_input_vs_unique_coverage.png) | DNA input against unique coverage |
| [fig5](figures/fig5_saturation.png) | Library saturation |
| [fig6](figures/fig6_lod_model.png) | LoD model by tier |
| [fig6b](figures/fig6b_lod95_vs_input.png) | LoD95 against input |
| [fig7](figures/fig7_variant_level_lod.png) | Variant-level LoD distribution |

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
code/      pipeline and analysis scripts
results/   output tables (TSV) and summary.json
figures/   output figures (PNG)
```
