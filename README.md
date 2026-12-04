# Cancer classification with machine learning in R

Two classification projects written as R Markdown reports. The first diagnoses breast cancer from measurements of cell nuclei. The second tells two types of acute leukemia apart using gene expression. Each report goes from raw data to a model that is tested on patients it never saw during training.

**Tools:** R, caret, random forest, support vector machines, LDA, kNN, PCA, Bioconductor (Biobase, golubEsets), ggplot2, R Markdown

| Project | Data | Best model | Result on held-out patients |
|---|---|---|---|
| [Breast cancer diagnosis](analysis/01_breast_cancer_classifier.md) | 569 patients, 30 cell-nucleus features (Wisconsin dataset, UCI) | RBF-kernel SVM | 99.1% accuracy and 100% sensitivity for malignancy (113 patients) |
| [Leukemia subtype, ALL vs AML](analysis/02_leukemia_gene_expression.md) | 72 patients, 7,129 genes (Golub et al. 1999) | Linear SVM | 94.1% accuracy on a separate 34-patient cohort |

<p align="center">
  <img src="analysis/figures/golub-pca-1.png" width="49%" alt="PCA of the leukemia expression data">
  <img src="analysis/figures/bc-cv-plot-1.png" width="49%" alt="Cross-validated accuracy by model">
</p>

## Breast cancer diagnosis ([report](analysis/01_breast_cancer_classifier.md))

- A PCA of the 30 features shows that the first component alone separates most malignant cases from benign ones.
- I compared four models (LDA, kNN, RBF SVM and random forest) on the same 10 cross-validation folds, so the comparison is fair. All four averaged at least 94.7% accuracy, and the SVM was best at 97.4%.
- On the 113 held-out patients the SVM reached 99.1% accuracy, 100% sensitivity and 98.6% specificity, with malignant as the positive class. Sensitivity matters most here, because a false negative is a missed cancer.
- The most important features were the shape of the nucleus (concave points, concavity) and its size (radius, area, perimeter).

## Leukemia subtype from gene expression ([report](analysis/02_leukemia_gene_expression.md))

- This dataset has far more genes than patients: 7,129 genes and only 38 training patients.
- I followed the preprocessing from Dudoit et al. (2002): limit the values to a fixed range, filter out genes that barely change, then take log10. Genes are filtered using the training patients only, so nothing leaks in from the test cohort. The filter keeps 3,051 genes, the same number Dudoit et al. reported.
- The linear SVM scored 94.1% on the separate 34-patient test cohort (2 errors, both AML samples called ALL). The random forest scored 85.3%.
- The most important genes include known myeloid markers such as CD33, cystatin C and zyxin.
- A second target, sample source (bone marrow or blood), shows how class imbalance can make accuracy misleading. For that model I report ROC, sensitivity and specificity instead.

## Run it

```bash
git clone https://github.com/David-W-netizen/cancer-classification-ml-r.git
cd cancer-classification-ml-r
Rscript install.R        # installs the CRAN and Bioconductor packages
Rscript render_all.R     # re-runs both reports and redraws the figures (about a minute)
```

Both reports set random seeds, so the numbers above come out the same on every run. I last rendered them with R 4.5.2 and caret 7.0.1.

## Files

```
analysis/01_breast_cancer_classifier.Rmd   report source (the .md next to it is the rendered report)
analysis/02_leukemia_gene_expression.Rmd
analysis/figures/                          plots used in the reports
data/wdbc.csv                              Wisconsin Diagnostic Breast Cancer data (UCI, CC BY 4.0)
R/theme.R                                  shared ggplot theme with a colour-blind-safe palette
install.R, render_all.R                    setup and re-run scripts
```

The leukemia data loads from the Bioconductor package `golubEsets`, so it needs no data file.

## Background

Both projects grew out of my coursework in BIFS 614 (Data Structures & Algorithms) for my M.S. in Bioinformatics at the University of Maryland Global Campus (Spring 2026). Since then I rewrote them so that every model is compared on the same folds, the gene filter cannot see the test data, and the final scores come from patients held out from training.

**References:** Golub T.R. et al. (1999). *Science* 286:531-537. Dudoit S., Fridlyand J. and Speed T.P. (2002). *JASA* 97:77-87. Street W.N., Wolberg W.H. and Mangasarian O.L. (1993). Nuclear feature extraction for breast tumor diagnosis. *Proc. SPIE* 1905.

---
David Wisnieski · MIT License
