---
title: "Predicting Gemcitabine sensitivity from gene expression"
subtitle: "A cancer cell line study on GDSC2"
author: "Mahyar Naeimi"
date: "December 2026"
geometry: margin=2.3cm
fontsize: 10pt
---

# The question

Cancer cell lines differ enormously in how strongly they respond to the same
drug. If that difference is written in their gene expression, a model trained
on cell lines could eventually help decide which treatment to try — and, more
immediately, point at the genes that carry the signal.

This project asks that question for one drug, gemcitabine, using the GDSC2
drug screen from the Wellcome Sanger Institute together with RNA-seq
expression from Cell Model Passports.

The result is a model reaching R² = 0.439 across 25 cross-validation folds
against a cancer-type baseline of 0.125, almost all of whose signal runs
through a single gene. Equally important is what the project could *not*
establish, which the final sections set out.

# Choosing what to predict

The GDSC2 release contains 242,036 experiments: 286 drugs across 969 cell
lines, covering 87.3% of possible combinations.

![The full drug × cell line matrix of AUC values, sorted by mean response.
Dark is sensitive. Variation along the drug axis dominates variation along the
cell line axis: a few dozen drugs are potent against almost everything, while
most of the matrix is pale.](../figures/01_response_matrix_heatmap.png){width=85%}

That picture sets the difficulty. Fixing one drug means taking a single
horizontal line out of this matrix and trying to predict the variation inside
it — the smaller of the two signals. A model trained across many drugs at once
can reach a high score simply by learning which drugs are potent, which is a
different and easier task. This distinction returns in the comparison with
published work.

Two properties made gemcitabine the right choice. It was screened on 960 cell
lines under a single compound identifier, and its responses vary widely
(AUC standard deviation 0.241) without being crushed against the limits of
the assay.

The first candidate, nutlin-3a, failed on exactly that second criterion: 84.6%
of its IC50 values lay above the highest tested concentration, and its AUC had
mean 0.938 with standard deviation 0.079. Almost nothing happened to almost
every cell line, so there was nothing to predict.

That check generalised into a finding. Across all 286 drugs, the correlation
between a drug's share of extrapolated values and the spread of its AUC is
−0.77. Drugs that work on everything are compressed against the floor; drugs
that work on nothing are compressed against the ceiling. The useful drugs are
in between.

**Target: `LN_IC50`**, the natural log of the concentration that halves cell
growth. Neither response measure is bimodal for gemcitabine, so this is a
regression problem; any sensitive/resistant split would impose an arbitrary
threshold.

# Assembling the features

Expression was joined to response on the Sanger model identifier, matching 944
of the 969 screened cell lines. The 25 that were lost are not a random
sample — 15 are mesothelioma, leaving 6 of 21 — which limits what can later be
said about that cancer type.

One decision in this stage mattered more than the rest. The expression file
mixes sequencing from two laboratories, Broad and Sanger, and 7.5% of the
matrix was missing. That missingness turned out to be perfectly structural:
every Broad model lacked exactly 4,706 genes and every Sanger model exactly
269, with zero variance within each group. The two pipelines annotate
different gene sets.

Keeping those genes would have meant that the *presence of a missing value*
identified the laboratory. Imputing them would have made that signal cleaner
rather than removing it. Both routes open a path for the model to learn the
laboratory instead of the biology, so only the 36,416 genes quantified in
every model were kept.

The laboratory difference is real but modest and, critically, does not
correlate with the target: gemcitabine response differs by source at p = 0.020
before accounting for cancer type and p = 0.671 after. The association runs
through tissue, not through the laboratory. All 944 cell lines were therefore
kept without batch correction, and the decision was tested later rather than
assumed.

**Final matrix: 944 cell lines × 36,416 genes**, as log2(TPM + 1), with no
missing values. Intersecting with gemcitabine responses leaves 935 cell lines
for modelling.

# What counts as success

A score means nothing without something to beat. Three baselines were built,
each answering a different question.

| Model | R² | RMSE | r |
|:--|--:|--:|--:|
| mean | 0.000 | 3.016 | — |
| cancer type only | 0.126 | 2.820 | 0.407 |
| ridge on expression | 0.371 | 2.391 | 0.610 |
| random forest (default) | 0.308 | 2.509 | 0.572 |

The cancer-type baseline is the important one. Gene expression carries tissue
of origin very loudly, and response differs sharply by cancer type — lymphoma
lines are far more sensitive than breast lines. A model could score well by
recognising tissue and nothing else, which would be useless for the biological
question.

![Out-of-fold predictions at the first modelling stage. The horizontal bands
in the left panel are the tissue baseline emitting one value per cancer type.
Both expression models are continuous and track the diagonal more closely. The
random forest shown here is untuned; tuning later reversed its standing
against ridge.](../figures/03_predicted_vs_measured.png){width=100%}

Two checks established that the model is not merely a tissue detector. Only
41% of its output can be reproduced from cancer type alone, and after removing
each cancer type's mean from both measured and predicted values the
correlation is still 0.463 across 901 cell lines in 25 cancer types. The model
discriminates *within* a cancer type — which is the clinically meaningful
capability, since a patient already knows which cancer they have.

# Comparing models fairly

Three methodological points decided the final numbers.

**Hyperparameter optimism was negligible, and fold noise was not.** Nested
cross-validation, which selects the regularisation strength inside each
training fold, gave 0.369 against the 0.371 obtained by tuning on everything —
a difference of 0.002, against a fold-to-fold standard deviation of 0.048. The
effect everyone warns about was twenty times smaller than the one nobody
mentions.

**The random forest's defeat was a default, not a method.** Scikit-learn
considers √p features per split, here 191 of 36,416. Raising that limit lifted
R² monotonically — 0.305 at 191, 0.350 at 1,800, 0.407 at 7,200, 0.443 at all
36,416. Feature randomness, normally the reason a forest works, was purely
harmful, which is itself evidence that the informative genes are very few.

**Repeated folds need a corrected test.** Two models scored on the same 25
folds share training data, so their differences are correlated and an ordinary
paired t-test is far too liberal. Using the Nadeau–Bengio corrected resampled
t-test:

| Model | R² (25 folds) | sd | vs ridge | corrected p |
|:--|--:|--:|--:|--:|
| cancer type only | 0.125 | 0.078 | — | — |
| ridge, nested | 0.368 | 0.048 | — | — |
| elastic net | 0.418 | 0.052 | +0.051 | 0.026 |
| random forest, tuned | 0.439 | 0.030 | +0.071 | 0.0055 |

A side observation: the simplest model is the least stable. The cancer-type
baseline ranges from −0.075 to 0.243 across the 25 folds, so ridge's worst
fold beats the baseline's best.

Most of the forest's advantage turns out to be sparsity rather than
non-linearity. The elastic net — a linear model that drives most coefficients
to zero — keeps 161 of 36,416 genes and recovers +0.050 of the forest's +0.071
margin. The remaining +0.021 is not statistically established.

# What the model learned

![Left: `SLFN11` expression is bimodal — a large group of cell lines in which
the gene is essentially silent, and a broad high-expressing group. Right: the
relationship with response, Spearman
−0.46.](../figures/04_slfn11.png){width=100%}

`SLFN11` dominates every model. Its random-forest importance is 0.185, 2.3
times the next gene. Under ridge it has the strongest negative coefficient at
−0.026; under the elastic net, −0.928 — thirty-six times larger, because ridge
must spread one gene's signal across every gene correlated with it while the
elastic net sets those partners to zero. A coefficient describes the model, not
the gene.

Fitted alone with a straight line, `SLFN11` reaches R² = 0.200 — more than the
entire cancer-type baseline. Although its expression is bimodal, the
*relationship* is not a step: a straight line scores 0.200, a single threshold
0.184, and a depth-3 tree 0.205.

This was not a gene the project went looking for. The canonical gemcitabine
genes carry no signal at all: `DCK`, the kinase that activates the drug, ranks
29,067 of 36,416; `SLC29A1`, its main transporter, ranks 12,107 with a
coefficient of the opposite sign to the literature. Basal expression of a
pathway gene is not the activity of that pathway — every cell line has enough
`DCK`, so its mRNA level does not separate responders from non-responders.

`SLFN11` is independently established. It is a known pan-cancer biomarker of
sensitivity to DNA-damaging chemotherapy, and two 2026 studies rank it first
for gemcitabine, one reporting its dominance as tissue-invariant.

A caution on the gene list: the elastic net selected 161 genes, but refitting
per fold showed only 23 appear in all five, while 323 appear in exactly one.
Reporting the 161 would have been reporting mostly noise.

# Does it hold up

Three threats were tested rather than assumed.

**The laboratory effect does no work.** It is real — it concentrates on the
fourth principal component, where a random Broad line exceeds a random Sanger
line 93% of the time — but rebuilding the model on the 392 Sanger lines alone
gives R² = 0.354, inside the range of five random subsamples of the same size
(0.325 to 0.395). Without that control, a lower score could equally have meant
the training set had shrunk.

Identifying what PC4 consists of explains why it is harmless. Its top loadings
are pseudogenes (44% against a 26% background) and antisense transcripts, with
no ribosomal or mitochondrial genes at all. `LINC` transcripts, which are
intergenic and whose reads are therefore unambiguous, are *depleted*. The
enriched categories are exactly those where a read could be assigned to more
than one locus, so PC4 is a difference in read mapping, not in biology.

**The model is data-limited, not method-limited.** Halving the training set
from 935 to 392 cost 0.076 in R². The entire gain from tuning and switching
model families was 0.071. More cell lines would buy as much as all of that
work.

**The extrapolated values are not driving the result.** 19% of gemcitabine
`LN_IC50` values lie above the highest tested concentration and were read off
a fitted curve rather than measured. Two checks were run.

Removing them leaves R² = 0.352 against a recomputed tissue baseline of 0.134,
so the model survives. But `SLFN11` alone falls from 0.200 to 0.127 — level
with the baseline — because low `SLFN11` predicts the resistant tail and that
tail is precisely what extrapolation removes.

Repeating the whole analysis on AUC, a target that is never extrapolated,
settles the ambiguity. On the 723 cell lines of the main concentration range,
every figure reproduces:

| Model | R² (AUC) | R² (`LN_IC50`) |
|:--|--:|--:|
| cancer type only | 0.106 | 0.109 |
| `SLFN11` alone | 0.205 | 0.192 |
| random forest, tuned | 0.434 | 0.432 |

`SLFN11` scores slightly *higher* on AUC. Here the extrapolated lines are all
still present; only their values are compressed into a band near 1.0 instead
of being stretched as far as 7.74. The signal survives compression but not
removal, so it lies in *which* cell lines are resistant, not in how far an
extrapolated number was stretched.

**Separating mechanism from tissue.** Trained on measured values only, the
forest promotes `NCKAP1L` above `SLFN11`. `NCKAP1L` is expressed only in
haematopoietic cells, and `PPIC` and `TJP1` read the same blood/solid axis from
the other side — the forest found one axis three times. Asking how much of each
gene's correlation survives *inside* solid tumours separates them, and the
answer reproduces across two targets and two different subsets:

| gene | `LN_IC50`, 758 lines | AUC, 723 lines |
|:--|--:|--:|
| `SLFN11` | 94% | 95% |
| `NCKAP1L` | 45% | 45% |
| `PPIC` | 50% | 46% |
| `TJP1` | 30% | 22% |

This also shows concretely where impurity importance misleads: it cannot
distinguish a gene that tracks the drug's mechanism from one that splits the
data into two tissue groups that happen to respond differently.

# Limits

**The drug was chosen for being favourable.** Per-drug published benchmarks run
from about 0.33 for a linear model to a mean of 0.50 for a neural network
across all GDSC drugs. This model reaches r = 0.671 on gemcitabine, at the
upper end — but gemcitabine was selected precisely for its high response
variance and low extrapolation, while those published means include the hard
drugs. Figures pooled across drugs, some above 0.85, are not comparable at all.

**The target has limited reproducibility.** GDSC2 and the independent PRISM
screen agree on gemcitabine at rho = 0.30 across 221 shared cell lines. Two
real laboratory screens of the same drug agree with each other less than this
model agrees with GDSC2, so part of the 0.671 is predicting one screen's
idiosyncrasies rather than transferable biology.

**Predictions are compressed.** The model ranks cell lines well but does not
reproduce the extremes of the measured range. This is expected shrinkage under
noise, and harmless for ranking, but it means the output should not be read as
an absolute IC50.

**Cell lines are not patients.** Nothing here was tested on tumours, and basal
expression in a cultured line is a poor model of a tumour in a body.

**One drug, one dataset.** Every number above describes gemcitabine in GDSC2.

# What would come next

More cell lines, before anything else — the data-limitation result says so
directly. Beyond that: extending to several DNA-damaging drugs to test whether
`SLFN11` behaves as the literature's tissue-invariance claim predicts;
validation against an independent screen, given the rho = 0.30 ceiling; and
asking what explains `SLFN11`'s bimodal expression, since the silenced group
is large and its mechanism would be the biologically interesting part.

# Reproducing this

Code, data sources and per-stage findings: **github.com/Mahyarnaeimi/GDSC-drug-response-prediction**

Six notebooks run in order, from initial data analysis through to the
robustness checks. The data is not redistributed; the repository documents
where each file comes from. Every model uses a fixed random seed, and the
metrics and out-of-fold predictions behind every table above are committed
alongside the code.

**Sources.** GDSC: Yang *et al.*, *Nucleic Acids Research* 2013; Iorio *et
al.*, *Cell* 2016. `SLFN11` as a chemosensitivity biomarker: Shee *et al.*,
*PLOS ONE* 14(11): e0224267, 2019.
