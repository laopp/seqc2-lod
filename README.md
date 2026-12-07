# SEQC2 liquid biopsy LoD modeling

Limit-of-detection (LoD) modeling for UMI-based ctDNA sequencing, built from raw FASTQ files of the
SEQC2 Oncopanel liquid biopsy study (IDT xGen ctDNA panel, site ST04, library LIB1).

## Samples (SRA)

| Sample | Run | Notes |
|---|---|---|
| BfIS_25ng | SRR13208862 | Background sample, used as a panel of normals |
| DfIS_25ng | SRR13208828 | 25 ng input |
| EfIS_10ng | SRR13208792 | 10 ng input |
| EfIS_25ng | SRR13208858 | 25 ng input (also used for real subsampling) |
| EfIS_50ng | SRR13208854 | 50 ng input |

Each run was downsampled to 40M read pairs.

## What the analysis covers

1. Background error at known-negative positions, by substitution class and consensus tier
   (raw reads, molecule, single-strand consensus, duplex).
2. Sensitivity against expected VAF for known-positive SNVs.
3. DNA input against unique molecular coverage.
4. Library saturation (in silico thinning, real subsampling, and extrapolation).
5. Binomial/Poisson LoD model per tier, plus a variant-level LoD using site-specific background.

## Headline result

Modelled LoD95 (molecule-consensus tier, Ef samples), from `results/lod_estimates.tsv`:

| Input | LoD95 (VAF) |
|---|---|
| 10 ng | 0.50% |
| 25 ng | 0.24% |
| 50 ng | 0.13% |

## Layout

- `code/` pipeline: `run_all.sh` drives `process_run.sh` per SRA run (UMI extraction, alignment,
  fgbio grouping and consensus); `analyze.py` writes tables to `results/`; `make_figures.py` writes `figures/`.
- `results/` TSV tables and `summary.json`.
- `figures/` PNG figures (fig0 to fig7).

Paths in the scripts point to the original analysis machine (`/home/user/lod`, a `bio` conda env with
samtools, bcftools, fgbio, bwa); adjust `L`, `WORK` and `OUT` before re-running.
