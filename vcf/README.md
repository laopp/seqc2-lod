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

## Running

```bash
pip install pandas numpy scipy statsmodels scikit-learn matplotlib
python3 vcf/code/parse.py vcf/data vcf/work/calls.csv.gz   # one table of all calls
python3 vcf/code/t1.py                                     # spike-in sites, consensus truth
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
including sub-threshold ones).

**Not fully reproducible from this repo yet:** the ILM VCFs and the ILM all-records table were not kept with
the archived inputs, so steps that include ILM fail without them. With the BRP/IDT/ROC/TFS data, `parse.py`,
`core.truth_ref` and the LoD95 fits in `s1.py` reproduce `tables/truth_ref.csv` and `tables/lod95.csv` exactly.

| Script | Role |
| --- | --- |
| `parse.py` | Parse per-library VCFs into one calls table |
| `core.py` | Load calls, call definition, spike-in detection, truth sets, detection matrix |
| `plotstyle.py` | Figure paths and the repo-wide plot style |
| `offsets.py` | Map ROC hg38 coordinates to hg19 using shared germline variants |
| `truth.py` | On-target fraction per panel |
| `explore.py`, `t1.py` | Exploration and truth setup |
| `s1.py`–`s4.py` | Section analyses |
