# GDSC drug-response prediction

Exploratory analysis of drug sensitivity in cancer cell lines, using the
GDSC2 screen (Genomics of Drug Sensitivity in Cancer, Sanger Institute).
The goal of the project is to build models that predict how a cancer cell
line responds to a drug. So far the work is the initial data analysis (IDA)
that decides what to predict and how.

## Data

The raw data is not stored in this repository (`data/` is git-ignored).
Download the GDSC2 fitted dose-response file (release 8.4, `GDSC2_fitted_dose_response_24Jul22.csv`)
from the GDSC data downloads at <https://www.cancerrxgene.org> and place it at:

```
data/raw/GDSC2_fitted_dose_response_24Jul22.csv
```

Each row is one experiment: one cancer cell line treated with one drug.
The file has 242,036 experiments, 286 drugs and 969 cell lines.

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
matplotlib, seaborn and Jupyter.

## Repository layout

```
notebooks/
  01_ida_drug_reponse.ipynb   Initial data analysis of the GDSC2 table
environment.yml               Conda environment
output*.png                   Figures from the analysis
```

## Notebook 01: initial data analysis

The notebook works through the following steps.

1. **Columns.** The 19 columns fall into three groups: experiment identifiers,
   cell line information (joined later on `COSMIC_ID`) and drug information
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

## Status

- [x] Initial data analysis of GDSC2 (notebook 01)
- [ ] Join the cell line table (gene expression) on `COSMIC_ID`
- [ ] Baseline regression models for Gemcitabine LN_IC50
- [ ] Evaluation with cell-line-held-out splits
