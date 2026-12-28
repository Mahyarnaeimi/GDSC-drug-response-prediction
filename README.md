# GDSC drug-response prediction

Can a cancer cell line's gene expression predict how strongly it responds to a
drug? This project works towards that question using the GDSC2 drug screen
(Genomics of Drug Sensitivity in Cancer, Wellcome Sanger Institute) together
with RNA-seq expression from Cell Model Passports.

Gene expression predicts Gemcitabine sensitivity substantially better than
cancer type alone --- R2 = 0.439 against 0.126 across 25 cross-validation
folds --- and it discriminates between cell lines *within* the same cancer
type, which a tissue-based prediction cannot. Almost all of that signal runs
through a single gene, `SLFN11`, independently reported as the leading
gemcitabine biomarker in the literature.

Notebook 05 tests that result rather than extending it, and narrows it in two
places: `SLFN11` alone beats the cancer-type baseline on the full data but not
on the 758 values that were actually measured rather than extrapolated, and the
model leans on tissue more than notebook 04 suggested once that resistant tail
is removed. The batch effect, by contrast, does no work at all.

Notebook 06 repeats the analysis on AUC, a target that is never extrapolated,
and reproduces every number: the forest reaches 0.434 against 0.432, and
`SLFN11` ranks first of 36,416 with 95% of its correlation surviving inside a
single lineage.

A standalone report covering the whole project — question, method, findings
and limits, for a reader who will not open the code — is in
[report/gdsc-report.pdf](report/gdsc-report.pdf).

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
  03_baselines_and_models.ipynb  Baselines, ridge and random forest
  04_nested_cv_and_interpretation.ipynb
                                 Nested CV, tuning, model comparison, interpretation
  05_robustness_and_writeup.ipynb
                                 Robustness checks and comparison with the literature
  06_auc_and_writeup.ipynb       The same analysis on AUC, a target with no extrapolation
figures/                         Figures produced by the notebooks
results/                         Metrics and out-of-fold predictions
report/
  gdsc-report.md                 Standalone project report, source
  gdsc-report.pdf                Standalone project report, 6 pages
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
- Gemcitabine was screened over five concentration ranges, all to a 10 µM
  ceiling, two of them dominant: 740 cell lines from 0.0001 µM and 206 from
  0.010005 µM, with 14 more spread across three small groups. (Notebook 01
  originally recorded two ranges; notebook 06 found the other three.) The
  official documentation defines AUC
  as a fraction of the area between the lowest and highest screening
  concentration, so AUC is not comparable between these two groups. This is why
  **LN_IC50 is the target**.
- Missing combinations have two causes. Solid rows and columns in the heatmap
  are drugs or cell lines that were deliberately not screened; scattered single
  gaps are most likely failed individual experiments. The second reading is an
  inference from the pattern, not something the file states.

Outputs: `figures/01_response_matrix_heatmap.png`,
`figures/01_gemcitabine_distributions.png`,
`figures/01_ic50_vs_auc_and_cancer_type.png`,
`figures/01_ic50_vs_auc_by_concentration_range.png`.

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

Outputs: `figures/02_pca_source_and_cancer_type.png`.

## Notebook 03: baselines and first models

The modelling target is Gemcitabine LN_IC50 for the 935 cell lines that have
both a drug response and expression data. All models are scored the same way:
5-fold cross-validation, pooled out-of-fold predictions, identical rows.

| Model | R2 | RMSE | Pearson r |
|:--|--:|--:|--:|
| mean (floor) | 0.000 | 3.016 | --- |
| cancer type only | 0.126 | 2.820 | 0.407 |
| ridge on expression | 0.371 | 2.391 | 0.610 |
| random forest | 0.308 | 2.509 | 0.572 |

1. **Baselines.** Three, each answering a different question: the mean defines
   the floor, cancer type isolates what tissue identity alone contributes, and
   a simple linear model tests whether complexity is earning anything. Cell
   lines without a cancer type are labelled `UNKNOWN` rather than dropped, so
   every model is scored on identical rows; unseen cancer types fall back to
   the overall training median.
2. **The tissue baseline is weaker than estimated.** Notebook 02 put it at
   about 0.22 from an in-sample calculation. Measured out of fold it is 0.126.
   The earlier figure computed each group's median from data that included the
   point being centred.
3. **Expression beats tissue by about three times.** Ridge over all 36,416
   genes reaches R2 = 0.371. The alpha curve is flat from 10 to 1,000, peaks at
   10,000 and falls at 100,000.
4. **The model is not merely a tissue detector.** Only 41% of its output is
   reproducible from cancer type alone, and after removing each cancer type's
   mean from both measured and predicted values the correlation is still 0.463
   across 901 cell lines in 25 cancer types. The model discriminates *within* a
   cancer type, which is the clinically relevant capability and something no
   tissue baseline can do.
5. **Ridge beats the random forest** (0.371 against 0.308). With the signal
   spread thinly across many genes, a forest examining 191 random genes per
   split usually misses it, while ridge weights all of them at once. The
   comparison is not yet fair: ridge received an alpha sweep and the forest a
   single default configuration.

R2 and squared correlation agree closely (0.371 against 0.372), so the
predictions are on the right scale, not merely in the right order.

The reported 0.371 is still optimistic, because the alpha was chosen by
comparing scores on the same data that produced them. Nested cross-validation
in notebook 04 will replace it.

Outputs: `results/03_metrics.csv`, `results/03_predictions.csv`,
`figures/03_predicted_vs_measured.png`.

## Notebook 04: nested cross-validation, tuning and interpretation

Every score below is the mean over 25 folds (`RepeatedKFold`, 5 splits x 5
repeats, `random_state=42`), so each model is measured on identical folds and
each has a spread rather than a single number.

| Model | R2 | sd | vs ridge | corrected p |
|:--|--:|--:|--:|--:|
| cancer type only | 0.125 | 0.078 | --- | --- |
| ridge, nested | 0.368 | 0.048 | --- | --- |
| elastic net | 0.418 | 0.052 | +0.051 | 0.026 |
| random forest, tuned | 0.439 | 0.030 | +0.071 | 0.0055 |

Two models scored on the same repeated folds share training data, so their
differences are correlated and an ordinary paired t-test is far too liberal.
The p-values above come from the **Nadeau & Bengio corrected resampled
t-test**, which inflates the variance by `1/k + n_test/n_train` to compensate.

1. **Hyperparameter optimism was negligible.** Nested cross-validation, which
   chooses alpha inside each training fold only, gives 0.369 against the 0.371
   of notebook 03. The difference is 0.002, against a fold-to-fold standard
   deviation of 0.048. The honest score was never the problem; fold noise is
   twenty times larger.
2. **The simpler model is the less stable one.** The cancer-type baseline
   ranges from -0.075 to 0.243 across the 25 folds. Ridge's *worst* fold beats
   the tissue baseline's *best* fold.
3. **One hyperparameter decided the random forest.** With scikit-learn's
   default `max_features="sqrt"`, each split considers 191 of 36,416 genes at
   random. Raising it lifts R2 monotonically: 0.305 at 191, 0.350 at 1,800,
   0.407 at 7,200, 0.443 at all 36,416. Feature randomness, normally the reason
   a forest works, is purely harmful here --- which is itself evidence that the
   signal sits in very few genes. Notebook 03's conclusion that ridge beats the
   forest was an artefact of leaving that default untouched.
4. **The forest depends less on tissue than ridge.** Only 0.345 of its output
   is reproducible from cancer type alone, against ridge's 0.414, and after
   centring both measured and predicted values within each cancer type it still
   correlates at r = 0.565 against ridge's 0.463.
5. **`SLFN11` dominates every model.** Forest importance 0.185, 2.3 times the
   next gene. `SLFN11` *alone*, fitted as a straight line, reaches R2 = 0.200
   --- more than the entire cancer-type baseline. This is a known pan-cancer
   biomarker of sensitivity to DNA-damaging chemotherapy, gemcitabine included
   (Shee *et al.*, 2019).
6. **The relationship is linear, not a threshold.** A switch-like relationship
   was the natural hypothesis and would have explained a tree-based model
   winning. It is wrong: straight line 0.200, single threshold 0.184, depth-3
   tree 0.205.
7. **The canonical gemcitabine genes carry no signal.** `DCK`, the kinase that
   activates the drug, ranks 29,067 of 36,416 in the forest. `SLC29A1`, its
   main transporter, ranks 12,107 and carries a coefficient of the opposite
   sign to the literature; `RRM1` ranks 6,975 and `CDA` 5,514. Basal expression
   of a pathway gene is not the same thing as the activity of that pathway.
8. **Most of the forest's advantage is sparsity, not non-linearity.** The
   elastic net keeps 161 of 36,416 genes and gives `SLFN11` a coefficient of
   -0.928, 36 times ridge's -0.026 --- ridge must spread the same signal across
   every correlated gene. Elastic net recovers +0.050 of the forest's +0.071
   advantage, so roughly 70% of the gap is explained by selecting genes rather
   than by curvature. The remaining +0.021 is not statistically established.
9. **Only 23 of the selected genes are stable.** Refitting the elastic net on
   each fold selects 179, 170, 175, 176 and 165 genes, but just 23 appear in
   all five, while 323 appear in exactly one. Five of the 23 are non-coding or
   pseudogenes and are not interpretable without further work. The 161-gene
   list from a single fit would have been mostly noise.

Outputs: `results/04_metrics.csv`, `results/04_predictions.csv`,
`results/04_fold_scores.csv`, `results/04_stable_genes.csv`,
`results/04_enet_coefficients_per_fold.csv`,
`results/04_rf_importances_top100.csv`, `figures/04_slfn11.png`.

## Notebook 05: robustness checks

No new model. The three threats deferred from earlier sessions are tested, and
the result is placed beside published work.

### PC4 is a mapping-ambiguity signature

Notebook 02 found a laboratory effect concentrated on PC4. Its top 500
loadings contain **no ribosomal and no mitochondrial genes** — the library-prep
explanation is wrong. They are pseudogenes (44% against a 26% background) and
antisense transcripts (2.4x enriched in the top 100). PC1, shown in notebook 02
to be biological, is *depleted* of pseudogenes at 8%, so this is a property of
PC4 rather than of low-expression genes in general.

`LINC` transcripts confirm the mechanism by their absence: they are
intergenic, nothing else sits where they sit, their reads are unambiguous, and
they are depleted on PC4. The enriched categories are precisely those where a
read could be assigned to more than one locus — a pseudogene nearly identical
to its parent, an antisense transcript overlapping its sense partner. PC4 is a
difference in mapping and quantification, not in biology.

### The batch effect does no work

Rebuilt on the 392 Sanger cell lines alone, the forest reaches R2 = 0.354 —
inside the range of five random subsamples of the same size (0.325 to 0.395,
mean 0.368). The control matters: without it, a lower score could equally mean
the training set had shrunk.

`SLFN11` itself is clean. Its own laboratory shift is 0.20 standard deviations
against PC4's 1.45, and the relationship with response holds separately in
Broad (r = -0.473, slope -1.32) and Sanger (r = -0.427, slope -1.06). A
technical artefact would be strong in one source and absent in the other.

### The model is data-limited, not method-limited

Halving the training set from 935 to 392 cost 0.076 in R2. The entire
algorithmic gain of notebook 04 — tuning `max_features` and moving from ridge
to a random forest — was 0.071. More cell lines would buy as much as all of
that work.

### Removing the extrapolated values narrows the claim

177 of 935 Gemcitabine values (18.9%) lie above the highest tested
concentration. Extrapolation happens when the drug never halved growth, so all
177 sit in the resistant tail.

On the 758 measured values the forest reaches R2 = 0.352 against the tissue
baseline's 0.134, so the model survives. But RMSE *falls* from 2.28 to 1.77
while R2 falls too, because the target's spread drops from 3.02 to 2.19 and R2
is a ratio to that spread. Reporting R2 alone would have been read as the model
getting worse.

Two results qualify notebook 04.

1. **`SLFN11` alone no longer beats the tissue baseline.** It falls from
   R2 = 0.200 on all 935 cell lines to 0.127 on the measured 758, where the
   baseline sits at 0.134. Low `SLFN11` is what predicts the resistant tail,
   and that tail is exactly what extrapolation removes.
2. **The model leans on tissue more than notebook 04 suggested.** On measured
   data 0.451 of its output is reproducible from cancer type and within-tissue
   r is 0.426, against 0.345 and 0.565 on the full data. A random subsample of
   758 gives 0.349 and 0.526, nearly the full-data values, so the shift is
   caused by the truncation and not by the smaller sample.

The reason is visible in the genes. Trained on measured data the forest ranks
`NCKAP1L` first and `SLFN11` second. `NCKAP1L` (`HEM1`) is expressed only in
haematopoietic cells; `PPIC` and `TJP1` read the same blood/solid axis from the
other side. The forest found one axis three times. Within-lineage correlation
separates them:

| gene | r overall | r within solid | retained |
|:--|--:|--:|--:|
| `NCKAP1L` | -0.483 | -0.215 | 45% |
| `PPIC` | +0.472 | +0.238 | 50% |
| `TJP1` | +0.463 | +0.141 | 30% |
| `SLFN11` | -0.361 | -0.341 | **94%** |

Restricted range deflates all four equally, so the comparison between them
holds even if each figure is pessimistic on its own. `SLFN11` was therefore not
weakened by this notebook: it dropped in the impurity ranking but is the only
leading gene whose signal survives inside a lineage. This is also a concrete
case of the bias noted in notebook 04 — impurity importance cannot tell a gene
that tracks the drug's mechanism from one that splits the data into two useful
tissue groups.

### Against published models

Figures pooled across drugs are not comparable: a model trained on many drugs
can score well by learning which drugs are potent, the trap identified in
notebook 01. Per-drug benchmarks run from 0.33 for a linear model to a mean of
0.50 for a dual-branch neural network on GDSC, with 0.6 reached on selected
drugs by ElasticNet. Our tuned forest reaches r = 0.671 on Gemcitabine, at the
upper end — but notebook 01 chose Gemcitabine for its high response variance
and low extrapolation, so this reflects drug selection as much as method.

Two 2026 studies independently rank SLFN11 first for gemcitabine. One finds it
the top feature among more than 2,300 for cisplatin, gemcitabine and
irinotecan; the other reports its dominance as tissue-invariant for
gemcitabine, unlike docetaxel and afatinib. That is the same property measured
here as 94% within-lineage retention.

One ceiling is worth stating. GDSC2 and the independent PRISM screen agree on
Gemcitabine at rho = 0.30 across 221 shared cell lines. Two real laboratory
screens of the same drug agree with each other less than our model agrees with
GDSC2, so part of the 0.671 is predicting the idiosyncrasies of one screen
rather than transferable biology.

Outputs: `results/05_robustness.csv`, `results/05_extrapolation.csv`.

## Notebook 06: the same analysis on a second target

Notebook 05 ended with a question it could not settle: is `SLFN11`'s signal in
the resistant tail real, or partly an artefact of reading values off a fitted
curve? Changing the target answers it. `LN_IC50` is extrapolated for 19% of
cell lines; AUC never is, because it is computed from the measured points
across the tested range.

AUC is only comparable within one concentration range, so the analysis is
restricted to the main range: 740 screened cell lines, 723 of them with
expression. Both targets are then run on those same 723 rows, so the only
thing that varies is the target.

| Model | R2 (AUC) | R2 (LN_IC50) | RMSE/sd (AUC) | RMSE/sd (LN_IC50) |
|:--|--:|--:|--:|--:|
| cancer type only | 0.106 | 0.109 | 0.945 | 0.944 |
| `SLFN11` alone | 0.205 | 0.192 | 0.892 | 0.899 |
| random forest, tuned | 0.434 | 0.432 | 0.752 | 0.754 |

Every figure reproduces, to three decimals on the scale-free measure.

**The curve-fitting artefact is ruled out.** `SLFN11` scores slightly *higher*
on AUC, not lower. Read together with notebook 05 the result is precise:
notebook 05 *removed* the resistant lines and `SLFN11` fell from 0.200 to
0.127, while here all 140 extrapolated lines are still present and only their
values are compressed, into a band near 1.0 instead of being stretched to 7.74.
The signal survives compression but not removal, so it lies in *which* cell
lines are resistant rather than in how far an extrapolated value was stretched.
Notebook 05's drop is better read as having removed the gene's subject matter:
recognising resistance is what `SLFN11` does.

**The gene-level picture transfers too.** On AUC, `SLFN11` ranks first of
36,416 with an importance 3.1 times the next gene — cleaner than the 2.3 times
of notebook 04. Within-lineage retention reproduces almost exactly across two
different targets and two different subsets of cell lines:

| gene | notebook 05 (LN_IC50, 758 lines) | notebook 06 (AUC, 723 lines) |
|:--|--:|--:|
| `SLFN11` | 94% | 95% |
| `NCKAP1L` | 45% | 45% |
| `PPIC` | 50% | 46% |
| `TJP1` | 30% | 22% |

Outputs: `results/06_two_targets.csv`.

## Roadmap

- [x] Initial data analysis of GDSC2 (notebook 01)
- [x] Expression data, join and batch-effect assessment (notebook 02)
- [x] Baselines: mean, cancer type alone, ridge and random forest (notebook 03)
- [x] Nested cross-validation, so the score is not inflated by hyperparameter
      choice; tune the random forest on the same footing as ridge (notebook 04)
- [x] Interpretation: which genes the model relies on, checked against known
      mechanisms of gemcitabine resistance (notebook 04)
- [x] Identify the genes loading on PC4 — a mapping-ambiguity signature of
      pseudogenes and antisense transcripts, not library preparation
      (notebook 05)
- [x] Compare the result against published GDSC models (notebook 05)
- [x] Robustness checks: Sanger-only cell lines; excluding extrapolated IC50
      values (notebook 05)
- [x] AUC restricted to the main concentration range, as a target with no
      extrapolation (notebook 06)
- [ ] Write-up

Permutation importance was planned as a check on the impurity ranking and has
been dropped. The bias found in notebook 05 is that impurity importance cannot
separate a gene tracking the drug's mechanism from one that splits the data
into two tissue groups — and permutation importance does not fix that. A
lineage marker genuinely improves predictions, so shuffling its column
genuinely degrades them and its permutation importance stays high. Permutation
importance corrects a different bias, the preference for high-cardinality
features. The right instrument for this confound is within-lineage retention,
which notebooks 05 and 06 already apply twice.

## Data citation

The data belongs to the Wellcome Sanger Institute. Please cite:

- Yang W. *et al.* Genomics of Drug Sensitivity in Cancer (GDSC): a resource for
  therapeutic biomarker discovery in cancer cells. *Nucleic Acids Research*,
  2013.
- Iorio F. *et al.* A Landscape of Pharmacogenomic Interactions in Cancer.
  *Cell*, 2016.

`SLFN11` as a biomarker of chemosensitivity:

- Shee K., Wells J.D., Jiang A., Miller T.W. Integrated pan-cancer gene
  expression and drug sensitivity analysis reveals SLFN11 mRNA as a solid
  tumor biomarker predictive of sensitivity to DNA-damaging chemotherapy.
  *PLOS ONE* 14(11): e0224267, 2019.

## Licence

MIT — see [LICENSE](LICENSE). The licence covers the code in this repository,
not the GDSC data.
