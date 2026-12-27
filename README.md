# GDSC drug-response prediction

Can a cancer cell line's gene expression predict how strongly it responds to a
drug? This project works towards that question using the GDSC2 drug screen
(Genomics of Drug Sensitivity in Cancer, Wellcome Sanger Institute) together
with RNA-seq expression from Cell Model Passports.

The work so far is the initial data analysis that decides *what* to predict and
*how*, and the preparation of the expression matrix that will be the model
input. Modelling has not started yet; the roadmap is at the end of this file.

## Data

The data is not stored in this repository (`data/` is git-ignored). Two files
are needed.

**Drug response** — GDSC2 fitted dose response, release 8.4:

```
https://ftp.sanger.ac.uk/pub/project/cancerrxgene/releases/release-8.4/GDSC2_fitted_dose_response_24Jul22.csv
```

**Gene expression** — RNA-seq summary archive from Cell Model Passports
(<https://cellmodelpassports.sanger.ac.uk/downloads>). The archive is 1.2 GB;
only the wide RSEM TPM table inside it is needed:

```bash
curl -fL -o data/raw/rnaseq.zip https://cog.sanger.ac.uk/cmp/download/rnaseq_merged_20260323.zip
unzip data/raw/rnaseq.zip "rnaseq_merged_rsem_tpm_20260323.csv" -d data/raw
```

Place both at:

```
data/raw/GDSC2_fitted_dose_response_24Jul22.csv
data/raw/rnaseq_merged_rsem_tpm_20260323.csv
```

### A note on the expression source

Most published GDSC work uses `Cell_line_RMA_proc_basalExp.txt`, the microarray
file from the GDSC1000 web resource. That resource has been retired and its
download links now fail, although many public repositories still reference them.
This project therefore uses the current Sanger source, which is RNA-seq rather
than microarray. The file name carries its release date (`20260323`) on purpose:
data sources move, and an analysis should record exactly which version it used.

### What a row means

In the response file, each row is one experiment: one cancer cell line treated
with one drug. There are 242,036 experiments covering 286 drugs and 969 cell
lines. Two response measures are used:

- **LN_IC50** — natural log of the drug concentration that halves cell growth.
  Lower means the cell line is more sensitive.
- **AUC** — area under the fitted dose-response curve, normalised over the
  tested concentration range. Lower also means more sensitive.

## Setup

```bash
conda env create -f environment.yml
conda activate gdsc
jupyter lab notebooks/
```

Python 3.12 with pandas, numpy, scipy, scikit-learn, matplotlib, seaborn,
pyarrow and Jupyter.

## Repository layout

```
notebooks/
  01_ida_drug_response.ipynb     Initial data analysis of the GDSC2 table
  02_expression_and_join.ipynb   Expression data, join and batch-effect assessment
figures/                         Figures produced by the notebooks
environment.yml                  Conda environment
```

## Notebook 01: initial data analysis

1. **Columns.** The 19 columns fall into three groups: experiment identifiers,
   cell line information, and drug information (`DRUG_ID`, `DRUG_NAME`,
   `PUTATIVE_TARGET`, `PATHWAY_NAME`).
2. **Size and coverage.** 87.3% of all drug x cell line combinations were
   tested. No (cell line, drug) pair appears twice.
3. **Missing and extrapolated values.** 70.7% of LN_IC50 values lie above the
   highest tested concentration, so they were extrapolated from the fitted
   curve rather than measured. Nine drug names are stored under two `DRUG_ID`s.
4. **Reliability versus informativeness.** Drugs with few extrapolated values
   are general cytotoxins whose AUC is compressed towards the floor; drugs that
   barely work are compressed towards the ceiling. Variation is largest for
   drugs in between. The correlation between extrapolation share and AUC spread
   is -0.77.
5. **Overview heatmap.** The full drug x cell line AUC matrix, sorted by mean
   AUC. Variation along the drug axis dominates variation along the cell line
   axis.
6. **Drug choice.** Nutlin-3a was the first candidate but proved a weak target
   (84.6% extrapolated, AUC compressed near 1). The analysis continues with
   **Gemcitabine**: 960 cell lines, 19% extrapolated, AUC standard deviation
   0.241, and a single `DRUG_ID`.
7. **Relationship between the two measures.** For Gemcitabine, LN_IC50 and AUC
   have a Spearman correlation of 0.96. Response also differs by TCGA cancer
   type.

### Findings that shape the modelling

- Neither LN_IC50 nor AUC is bimodal for Gemcitabine, so the task is
  **regression**. A sensitive/resistant split would need an arbitrary threshold.
- Gemcitabine was screened over two concentration ranges (from 0.0001 µM for
  740 cell lines, from 0.01 µM for 206). The official documentation defines AUC
  as a fraction of the area between the lowest and highest screening
  concentration, so AUC is not comparable between these two groups. This is why
  **LN_IC50 is the target**.
- Missing combinations have two causes. Solid rows and columns in the heatmap
  are drugs or cell lines that were deliberately not screened; scattered single
  gaps are most likely failed individual experiments. The second reading is an
  inference from the pattern, not something the file states.

## Notebook 02: expression data and the join

1. **Join.** Response and expression are joined on `SANGER_MODEL_ID`, which is
   unique on both sides. 944 of 969 screened cell lines have expression data.
   The loss is not random: 15 of the 25 are mesothelioma lines, leaving 6 of 21.
2. **Sequencing source.** The expression file mixes Broad (547 of the matched
   cell lines) and Sanger (397) sequencing, and the share differs sharply by
   cancer type — from 0.12 in LUAD to 0.63 in COREAD against an overall 0.42.
3. **Source and response.** Gemcitabine LN_IC50 differs by source (p = 0.020),
   but the difference vanishes after subtracting each cancer type's median
   (p = 0.67). The association runs through tissue, not through the laboratory.
   The same comparison shows that cancer type alone accounts for roughly 20% of
   the variance in Gemcitabine response — the figure any expression model must
   beat.
4. **Gene filtering.** Missing values follow the source exactly: every Broad
   model lacks 4,706 genes and every Sanger model 269, with zero variance
   within each group. The two pipelines use different gene annotations. Keeping
   those genes would let the *presence of a missing value* identify the
   laboratory, and imputing them would make that signal cleaner still. Only the
   36,416 genes quantified in every model are kept.
5. **Matrix.** 944 cell lines x 36,416 genes as log2(TPM + 1), with no missing
   values.
6. **PCA and batch effect.** PC1 (11.2% of variance) is not associated with
   source (p = 0.14) and separates blood cancers from solid tumours: the 166
   cell lines in the detached cluster are leukaemia, lymphoma and myeloma lines.
   The source effect is concentrated in later components. On PC4 (3.5% of
   variance) a randomly chosen Broad line exceeds a randomly chosen Sanger line
   93% of the time; on PC5 (2.2%), 78% of the time.
7. **Decision.** All 944 cell lines are kept without batch correction. A batch
   effect biases results when it correlates with the target, and this one does
   not (step 3). It remains a source of noise, and it will distort any feature
   selection based on raw variance, so a Sanger-only run is planned as a
   robustness check.

The notebook writes two files used for modelling:

```
data/processed/expression_log2tpm.parquet
data/processed/cell_line_meta.csv
```

## Roadmap

- [x] Initial data analysis of GDSC2 (notebook 01)
- [x] Expression data, join and batch-effect assessment (notebook 02)
- [ ] Baselines: mean, cancer type alone, simple linear model
- [ ] Regression models for Gemcitabine LN_IC50, with cross-validation and
      feature selection performed inside each training fold
- [ ] Interpretation: which genes the model relies on, checked against known
      mechanisms of gemcitabine resistance
- [ ] Robustness checks: Sanger-only cell lines; excluding extrapolated IC50
      values; AUC restricted to the main concentration range
- [ ] Write-up

## Data citation

The data belongs to the Wellcome Sanger Institute. Please cite:

- Yang W. *et al.* Genomics of Drug Sensitivity in Cancer (GDSC): a resource for
  therapeutic biomarker discovery in cancer cells. *Nucleic Acids Research*,
  2013.
- Iorio F. *et al.* A Landscape of Pharmacogenomic Interactions in Cancer.
  *Cell*, 2016.

## Licence

MIT — see [LICENSE](LICENSE). The licence covers the code in this repository,
not the GDSC data.
