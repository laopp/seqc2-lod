# Vendor VCF analysis: analytical validation and LoD across five ctDNA assays

This folder analyses the **vendor-pipeline VCF files** from the SEQC2 Oncopanel liquid biopsy study for
BRP, IDT, ILM, ROC and TFS. It covers sensitivity vs. VAF, LoD95 curves by input mass, VAF accuracy,
repeatability, panel coverage, cross-panel concordance, false positives, variance components, a
molecular-sampling model, threshold optimisation and an MRD simulation. The FASTQ re-analysis of the
IDT panel lives in [`../code`](../code), and the two are compared in [`../compare`](../compare).

| Folder | Contents |
| --- | --- |
| `code/` | Analysis scripts (shared helpers come from [`../common/seqc2.py`](../common/seqc2.py)) |
| `figures/` | `01`–`15` single figures, `sec1`–`sec4` composite section figures |
| `tables/` | LoD95, specificity, library QC, truth set, residuals, recurrent artefacts, MRD aggregation |

## Figures

### 1. Analytical performance: sensitivity, LoD95, VAF accuracy, repeatability
![Section 1: analytical performance](figures/sec1_analytical_v2.png)

### 2. Bioinformatics: panel coverage, cross-panel concordance, spectrum, QC
![Section 2: bioinformatics](figures/sec2_bioinformatics_v2.png)

### 3. Modelling: variance components, molecular sampling, FP classifier, thresholds
![Section 3: modelling](figures/sec3_modeling_v2.png)

### 4. MRD: multi-site simulation and background-aware calling
![Section 4: MRD](figures/sec4_mrd_v2.png)

### IDT: vendor VCF vs FASTQ re-calling
![IDT vendor VCF vs FASTQ](../compare/idt_vendor_vs_fastq.png)

Single-panel versions (`01`–`15`) are in [`figures/`](figures).

## Data

Data is not stored in git. Put it under `vcf/data/` (or point `SEQC2_VCF_DATA` elsewhere):

```
vcf/data/raw/{BRP2,IDT2,ROC2,TFS2,ILM2}/Sample*.vcf.gz   per-library VCFs (unpack the *2.tar.gz archives here)
vcf/data/bed/LBx_*.bed                                   panel BED files (Panel_BED_files.zip)
vcf/data/reference/KnownPositives_hg19.vcf.gz            SEQC2 truth (figshare 13511829)
vcf/data/reference/KnownPositives_hg19ToHg38.vcf.gz
vcf/data/reference/KnownNegatives_{hg19,hg38}.bed.gz
```

The VCFs and panel BEDs come with the SEQC2 liquid biopsy data release (Gong et al. 2022, *Scientific Data*);
the truth files are on figshare (13511829, Jones et al. 2021, *Genome Biology*).

ILM2 (Illumina TruSight Tumor 170, 72 VCFs) is figshare article
[13412258](https://figshare.com/articles/dataset/13412258): one file, `ILM2.tar.gz`, 804,070,457 bytes,
md5 `2c0320fb34ed9315a34e33211a5d198c`. Its VCFs are 7–14 MB each because they also list reference
positions across the panel (parse.py skips those).

```bash
curl -L -o ILM2.tar.gz https://ndownloader.figshare.com/files/25815983
md5sum ILM2.tar.gz   # 2c0320fb34ed9315a34e33211a5d198c
tar xzf ILM2.tar.gz -C vcf/data/raw   # -> vcf/data/raw/ILM2/SampleXX_ILM2_STnn_NNng_LIBn.vcf.gz
```

## Running

```bash
pip install pandas numpy scipy statsmodels scikit-learn matplotlib
python3 vcf/code/parse.py vcf/data vcf/work/calls.csv.gz   # one table of all calls
python3 vcf/code/t1.py                                     # spike-in sites, consensus truth (writes work/spikein.pkl for s1)
python3 -c "import sys; sys.path.insert(0,'vcf/code'); from core import *; truth_ref(load()).to_csv(W+'truth_ref.csv',index=False)"
python3 vcf/code/ilm_allrecords.py                         # ILM candidate records for the s4 panel of normals
python3 vcf/code/s1.py   # analytical performance   (figures 01-05)
python3 vcf/code/s2.py   # bioinformatics / panels   (06-09)
python3 vcf/code/s3.py   # modelling                 (10-13)
python3 vcf/code/s4.py   # MRD                       (14-15)
```

Environment variables: `SEQC2_VCF_DATA` (inputs, default `vcf/data`), `SEQC2_VCF_WORK` (intermediates,
default `vcf/work`), `SEQC2_VCF_FIG` and `SEQC2_VCF_TABLES` (outputs, default `vcf/figures`, `vcf/tables`).
Most tables are written to the work folder first; the copies in `tables/` are the published versions.

`s1`–`s4` read `work/truth_ref.csv` (the reference-based truth from `core.truth_ref`; a copy is in
`tables/truth_ref.csv`). `s4` also needs `work/ilm_allrecords.csv.gz` (all ILM candidate records,
including sub-threshold ones), written by `ilm_allrecords.py`.

**Reproducibility:** with all five archives (ILM2 included) the steps above reproduce every table in
`tables/` exactly (`truth_ref`, `lod95`, `specificity`, `library_qc`, `per_variant_residuals`,
`recurrent_artifacts`, `molecular_model`, `empirical_aggregation`). Figures 01, 02, 04, 11 and 14 are
pixel-identical; the others differ only in anti-aliasing from the plotting library version.

| Script | Role |
| --- | --- |
| `parse.py` | Parse per-library VCFs into one calls table |
| `ilm_allrecords.py` | ILM candidate records (all filters) for the s4 panel of normals |
| `core.py` | Load calls, call definition, spike-in detection, truth sets, detection matrix |
| `plotstyle.py` | Figure paths and the repo-wide plot style |
| `offsets.py` | Map ROC hg38 coordinates to hg19 using shared germline variants |
| `truth.py` | On-target fraction per panel |
| `explore.py`, `t1.py` | Exploration and truth setup |
| `s1.py`–`s4.py` | Section analyses |
