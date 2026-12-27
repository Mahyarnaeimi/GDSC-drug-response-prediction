# GDSC drug-response prediction

Exploratory analysis of drug sensitivity in cancer cell lines, using the
GDSC2 screen (Genomics of Drug Sensitivity in Cancer, Sanger Institute).
The goal of the project is to build models that predict how a cancer cell
line responds to a drug. So far the work is the initial data analysis (IDA)
that decides what to predict and how, and the preparation of the gene
expression data that will be used as input.

## Data

The data is not stored in this repository (`data/` is git-ignored). Two files
are needed:

- **Drug response:** the GDSC2 fitted dose-response file (release 8.4) from
  <https://www.cancerrxgene.org>.
- **Gene expression:** the merged RNA-seq TPM file from Cell Model Passports
  (<https://cellmodelpassports.sanger.ac.uk/downloads>).

Place them at:

```
data/raw/GDSC2_fitted_dose_response_24Jul22.csv
data/raw/rnaseq_merged_rsem_tpm_20260323.csv
```

Each row is one experiment: one cancer cell line treated with one drug.
The response file has 242,036 experiments, 286 drugs and 969 cell lines.

Two response measures are used:

- **LN_IC50**: the natural log of the drug concentration that halves cell growth.
  Lower LN_IC50 means the cell line is more sensitive to the drug.
- **AUC**: the area under the dose-response curve. Lower AUC also means more sensitive.

## Setup

```bash
conda env create -f environment.yml
conda activate gdsc
jupyter lab notebooks/
```

The environment uses Python 3.12 with pandas, numpy, scipy, scikit-learn,
matplotlib, seaborn, pyarrow and Jupyter.

## Repository layout

```
notebooks/
  01_ida_drug_reponse.ipynb     Initial data analysis of the GDSC2 table
  02_expression_and_join.ipynb  Expression data, join and batch-effect assessment
environment.yml                 Conda environment
output*.png                     Figures from the analysis
```

## Notebook 01: initial data analysis

The notebook works through the following steps.

1. **Columns.** The 19 columns fall into three groups: experiment identifiers,
   cell line information and drug information
   (`DRUG_ID`, `DRUG_NAME`, `PUTATIVE_TARGET`, `PATHWAY_NAME`).
2. **Size and coverage.** 87.3% of all drug x cell line combinations were tested.
   No (cell line, drug) pair appears twice.
3. **Missing and extrapolated values.** 70.7% of LN_IC50 values lie above the
   highest tested concentration, so they are extrapolated rather than measured.
   Nine drug names are stored under two DRUG_IDs.
4. **Reliability versus informativeness.** Drugs with few extrapolated values
   are general cytotoxins whose AUC is compressed toward the floor. Drugs that
   barely work are compressed toward the ceiling. Variation is largest for
   drugs in between. The correlation between extrapolation share and AUC
   spread is -0.77.
5. **Overview heatmap.** The full drug x cell line AUC matrix, sorted by mean AUC.
   The drug axis dominates the variation.
6. **Drug choice.** Nutlin-3a was the first candidate but proved a weak target
   (84.6% extrapolated, AUC compressed near 1). The analysis continues with
   **Gemcitabine**: 960 cell lines, 19% extrapolated, AUC standard deviation 0.241.
7. **Relationship between the two measures.** For Gemcitabine, LN_IC50 and AUC
   have a Spearman correlation of 0.959. Response also differs by TCGA cancer type.

### Findings that shape the modelling

- Neither LN_IC50 nor AUC is bimodal for Gemcitabine, so the task is
  **regression**. A sensitive/resistant split would require an arbitrary threshold.
- Gemcitabine was screened over two concentration ranges (from 0.0001 µM for
  740 cell lines, from 0.01 µM for 206). AUC is averaged over the tested range,
  so AUC values are not directly comparable between these groups. Treat this
  as a batch effect.
- Missing values have two sources. Solid white rows and columns in the heatmap
  are drugs or cell lines with little coverage. Scattered single gaps are most
  likely failed individual experiments. This second reading is an inference
  from the pattern, not something the file states.

## Notebook 02: expression data and join

1. **Join.** Response and expression are joined on the Sanger model ID
   (`SANGER_MODEL_ID`). 944 of 969 screened cell lines have expression data.
   15 of the 25 without it are mesothelioma lines, leaving 6 of 21 in the data.
2. **Sequencing source.** The expression file mixes Broad (547 cell lines) and
   Sanger (397) sequencing, and the share of each differs between cancer types.
3. **Source and response.** Gemcitabine LN_IC50 differs by source (p = 0.020),
   but not after subtracting each cancer type's median (p = 0.67).
4. **Gene filtering.** Missing genes follow the source (11.4% per Broad model,
   0.7% per Sanger model). Only genes quantified in every model are kept, so
   that the pattern of missing values cannot reveal the source.
5. **Matrix.** 944 cell lines x 36,416 genes, as log2(TPM + 1), without missing
   values.
6. **PCA.** PC1 is not clearly associated with source (p = 0.14). The source
   effect is strongest in PC4 and PC5. A separate cluster of 166 cell lines
   along PC1 consists largely of blood cancers.

The notebook writes two files used for modelling:

```
data/processed/expression_log2tpm.parquet
data/processed/cell_line_meta.csv
```

## Status

- [x] Initial data analysis of GDSC2 (notebook 01)
- [x] Join gene expression on `SANGER_MODEL_ID` (notebook 02)
- [ ] Baseline regression models for Gemcitabine LN_IC50
- [ ] Evaluation with cell-line-held-out splits
