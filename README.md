# Genomic Selection Toolkit (R & Python)

[![Run genomic selection toolkit](https://github.com/diribac/genomic-selection-toolkit/actions/workflows/run-toolkit.yml/badge.svg)](https://github.com/diribac/genomic-selection-toolkit/actions/workflows/run-toolkit.yml)

A reproducible **genomic prediction** workflow for a sorghum breeding panel, written in both **R** and **Python**. It compares three prediction models on two traits with different genetic architectures, using two cross-validation designs that answer different breeding questions.

> **Note:** the data are **simulated**, and the true breeding values are known, so each model's *real* accuracy can be measured. No real breeding-program data are used.

---

## 🧬 What the toolkit does

**Models** (all fitted with REML, written from scratch so the R and Python code match line by line)

| Model | Idea | When it should help |
|---|---|---|
| **GBLUP** | Genomic relationship matrix (VanRaden 2008). Equivalent to ridge-regression BLUP (rrBLUP) | Polygenic traits |
| **RKHS** | Gaussian kernel on marker distances | Traits with non-additive or complex genetic similarity |
| **GBLUP + top marker** | The strongest marker *in the training set* is fitted as a fixed effect, with GBLUP on the background | Traits controlled by a major gene |

**Validation designs**

- **Random 5-fold cross-validation, repeated 5 times.** Can we predict new lines from the same breeding population?
- **Leave one subpopulation out.** Can we predict a genetically different group, such as new germplasm brought into the program?

**Two accuracy measures**

- **Predictive ability** = cor(prediction, observed phenotype). This is what you can measure with real data.
- **Prediction accuracy** = cor(prediction, true breeding value). It is only available in simulations, and shows how well the model captures genetic merit.

## 🌾 The simulated panel

| | |
|---|---|
| Lines | 300 inbred lines in 3 subpopulations |
| Markers | 3,124 SNPs (MAF ≥ 5%) on 10 sorghum-sized chromosomes, haplotype-block LD |
| Grain yield | Highly polygenic: 500 small-effect loci, genomic h² = 0.51 |
| Anthracnose severity | **Two major QTL** (chr 3: 20%, chr 8: 10% of variance) + 300 small-effect loci, genomic h² = 0.69 |

## 📊 Results

**Random 5-fold CV** (mean ± SD over 5 repetitions)

| Trait | Model | Predictive ability | Prediction accuracy |
|---|---|---|---|
| Grain yield | **GBLUP** | **0.542 ± 0.006** | **0.715** |
| Grain yield | RKHS | 0.539 ± 0.006 | 0.717 |
| Grain yield | GBLUP + top marker | 0.519 ± 0.011 | 0.691 |
| Anthracnose | GBLUP | 0.475 ± 0.015 | 0.584 |
| Anthracnose | RKHS | 0.469 ± 0.010 | 0.582 |
| Anthracnose | **GBLUP + top marker** | **0.590 ± 0.013** | **0.768** |

**Leave one subpopulation out** (mean over the 3 subpopulations)

| Trait | GBLUP | RKHS | GBLUP + top marker |
|---|---|---|---|
| Grain yield | 0.324 | 0.317 | 0.228 |
| Anthracnose | 0.315 | 0.307 | **0.488** |

![Cross-validation accuracy](figures/R_cv_accuracy.png)
![Random CV vs new subpopulation](figures/R_cv_vs_new_subpopulation.png)
![Predicted vs observed](figures/R_predicted_vs_observed.png)

**What the results show**

- **Match the model to the genetic architecture.** For polygenic yield, GBLUP and RKHS perform the same, and adding a "major gene" marker slightly *hurts*, because there isn't one. For anthracnose, fitting the major-QTL marker raises predictive ability from 0.48 to 0.59 and true accuracy from 0.58 to 0.77.
- **Predicting a new genetic group is much harder.** For yield, predictive ability falls from 0.54 to 0.32 when a whole subpopulation is left out. Relationships between training and prediction sets drive GBLUP accuracy.
- **Major-gene markers transfer across groups.** The anthracnose QTL has the same effect in every subpopulation, so the marker-assisted model keeps most of its accuracy (0.49). This is the logic behind combining marker-assisted selection with genomic selection for disease resistance.
- **Random CV can be optimistic in a structured panel.** Part of the random-CV accuracy comes from predicting subpopulation means (see the clusters in the scatter plot). That is why the leave-one-subpopulation-out test matters.

## ▶️ How to run

```bash
pip install -r requirements.txt
python python/simulate_gs_data.py     # creates data/ (already included in this repository)
python python/gs_analysis.py          # Python  -> results/py_*, figures/py_*
Rscript R/gs_analysis.R               # R       -> results/R_*,  figures/R_*
python python/check_r_vs_python.py    # confirms both give the same answers
```

R needs only `ggplot2`. Run everything from the main project folder. A full run takes a few seconds.

### ⚙️ Automated with GitHub Actions

Every change to the code triggers [`.github/workflows/run-toolkit.yml`](.github/workflows/run-toolkit.yml). On GitHub's servers it simulates the data, runs both toolkits, checks that R and Python agree, and commits the updated `data/`, `results/` and `figures/` back to the repository.

## 📁 Repository structure

```
genomic-selection-toolkit/
├── .github/workflows/run-toolkit.yml   # automation
├── R/gs_analysis.R                     # full toolkit in R
├── python/
│   ├── gs_analysis.py                  # full toolkit in Python
│   ├── simulate_gs_data.py             # how the panel was simulated
│   └── check_r_vs_python.py            # consistency check
├── data/                               # genotypes, phenotypes, CV folds, true breeding values
├── results/                            # accuracy by fold, summaries, heritability
└── figures/                            # accuracy plots, predicted vs observed
```

## 🧠 Notes for learners

- **No leakage:** the kernels use markers only, the CV folds are fixed in `data/cv_folds.csv`, and the "top marker" is re-selected inside every training set. Selecting it on all lines first would inflate accuracy.
- **GBLUP = rrBLUP:** predicting from a genomic relationship matrix gives the same result as shrinking all marker effects equally (ridge regression). The two are different views of one model.
- **Predictive ability vs accuracy:** with real data, accuracy is often estimated as predictive ability / √h².
- **Using real data:** replace `data/genotypes.csv` with your 0/1/2 marker matrix and `data/phenotypes.csv` with line BLUEs. Then generate your own fold assignments, ideally including a scenario that matches how the model will actually be used (new families, new environments or new germplasm).

## 🔗 Related projects

- [gwas-pipeline](https://github.com/diribac/gwas-pipeline): finding the QTL in the first place
- [sorghum-breeding-data-analysis](https://github.com/diribac/sorghum-breeding-data-analysis): field trial analysis and heritability

## 👤 Author

**Diriba Chere**, Plant Breeder & Quantitative Geneticist, Kansas State University
[GitHub profile](https://github.com/diribac) · [Google Scholar](https://scholar.google.com/citations?user=E4BavlcAAAAJ&hl=en) · [ORCID](https://orcid.org/0000-0002-3040-284X)
