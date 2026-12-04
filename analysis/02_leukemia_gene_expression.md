Classifying acute leukemia (ALL vs AML) from microarray gene expression
================
David Wisnieski

- [Question](#question)
- [1. Load the cohorts](#1-load-the-cohorts)
- [2. Preprocess the arrays (standard Golub/Dudoit
  pipeline)](#2-preprocess-the-arrays-standard-golubdudoit-pipeline)
- [3. Unsupervised view: PCA](#3-unsupervised-view-pca)
- [4. Train classifiers (cross-validated on the training
  cohort)](#4-train-classifiers-cross-validated-on-the-training-cohort)
- [5. Independent test cohort (34 patients never seen in
  training)](#5-independent-test-cohort-34-patients-never-seen-in-training)
- [6. Most informative genes](#6-most-informative-genes)
- [7. Harder target: can expression predict sample source (bone marrow
  vs
  blood)?](#7-harder-target-can-expression-predict-sample-source-bone-marrow-vs-blood)
- [Takeaways](#takeaways)

## Question

Golub *et al.* (1999, *Science*) showed that acute lymphoblastic
leukemia (ALL) and acute myeloid leukemia (AML) can be told apart from
gene expression alone. Here I reproduce that result with current
machine-learning tools. The hard part is the classic **“p ≫ n”**
problem: **7,129 genes measured on only 38 training patients**. With so
few samples, careful preprocessing and testing on a separate cohort
matter more than the choice of model.

**Data:** the `golubEsets` Bioconductor package, with Affymetrix Hu6800
arrays from a 38-sample training cohort and an independent 34-sample
test cohort.

## 1. Load the cohorts

``` r
library(golubEsets)
library(Biobase)
library(caret)
library(ggplot2)

data(Golub_Train); data(Golub_Test)
train_x <- t(exprs(Golub_Train)); train_y <- Golub_Train$ALL.AML
test_x  <- t(exprs(Golub_Test));  test_y  <- Golub_Test$ALL.AML

rbind(train = table(train_y), test = table(test_y))
```

    ##       ALL AML
    ## train  27  11
    ## test   20  14

``` r
dim(train_x)   # samples x genes
```

    ## [1]   38 7129

## 2. Preprocess the arrays (standard Golub/Dudoit pipeline)

Raw Hu6800 intensities include negative and saturated values. I follow
the preprocessing from Dudoit *et al.* (2002):

1.  **Threshold:** floor values at 100 and cap them at 16,000.
2.  **Filter:** keep genes whose max/min ratio is above 5 and max − min
    difference is above 500 in the **training set only**, so no
    information leaks from the test set.
3.  **Transform:** take log10 of the values.

``` r
clip <- function(m) pmin(pmax(m, 100), 16000)
train_c <- clip(train_x); test_c <- clip(test_x)

keep <- apply(train_c, 2, function(g) max(g) / min(g) > 5 && (max(g) - min(g)) > 500)
train_p <- log10(train_c[, keep]); test_p <- log10(test_c[, keep])
cat(sum(keep), "of", ncol(train_x), "genes retained after filtering\n")
```

    ## 3051 of 7129 genes retained after filtering

## 3. Unsupervised view: PCA

``` r
pca <- prcomp(train_p, center = TRUE, scale. = TRUE)
ve  <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pc  <- data.frame(pca$x[, 1:2], type = train_y)

ggplot(pc, aes(PC1, PC2, colour = type, shape = type)) +
  geom_point(size = 3, alpha = 0.9) +
  scale_colour_manual(values = class_cols[c("ALL", "AML")]) +
  scale_shape_manual(values = c(ALL = 16, AML = 17)) +
  labs(title = "Training cohort: PCA of filtered, log-transformed expression",
       x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), colour = NULL, shape = NULL) +
  theme_portfolio()
```

![](figures/golub-pca-1.png)<!-- -->

Without using any labels, AML samples already cluster at high PC2,
though the overlap with ALL is substantial. PC1 (the largest source of
variance) is mostly *not* about subtype. The two classes aren’t cleanly
separable in an unsupervised view, which is why a supervised model is
needed.

## 4. Train classifiers (cross-validated on the training cohort)

``` r
set.seed(123)
ctrl <- trainControl(method = "repeatedcv", number = 5, repeats = 3)
train_df <- data.frame(train_p, type = train_y)

# caret::train, because Bioconductor loads generics, which also exports a train()
rf_fit  <- caret::train(type ~ ., data = train_df, method = "rf",        trControl = ctrl, ntree = 500)
svm_fit <- caret::train(type ~ ., data = train_df, method = "svmLinear", trControl = ctrl,
                        preProcess = c("center", "scale"))

cv <- rbind(`Random forest` = getTrainPerf(rf_fit)[1:2], `Linear SVM` = getTrainPerf(svm_fit)[1:2])
round(setNames(cv, c("CV accuracy", "CV kappa")), 3)
```

    ##               CV accuracy CV kappa
    ## Random forest       0.964    0.899
    ## Linear SVM          0.974    0.927

## 5. Independent test cohort (34 patients never seen in training)

``` r
test_df <- data.frame(test_p)
eval_model <- function(fit) {
  cm <- confusionMatrix(predict(fit, test_df), test_y, positive = "AML")
  c(Accuracy = cm$overall[["Accuracy"]], Sensitivity = cm$byClass[["Sensitivity"]],
    Specificity = cm$byClass[["Specificity"]], Errors = sum(cm$table) - sum(diag(cm$table)))
}
test_results <- rbind(`Random forest` = eval_model(rf_fit), `Linear SVM` = eval_model(svm_fit))
round(test_results, 3)
```

    ##               Accuracy Sensitivity Specificity Errors
    ## Random forest    0.853       0.643           1      5
    ## Linear SVM       0.941       0.857           1      2

``` r
confusionMatrix(predict(svm_fit, test_df), test_y, positive = "AML")$table
```

    ##           Reference
    ## Prediction ALL AML
    ##        ALL  20   2
    ##        AML   0  12

## 6. Most informative genes

``` r
imp <- varImp(rf_fit, scale = TRUE)$importance
top <- head(imp[order(-imp$Overall), , drop = FALSE], 12)
top$probe <- reorder(rownames(top), top$Overall)

ggplot(top, aes(Overall, probe)) +
  geom_col(fill = class_cols[["ALL"]], width = 0.6) +
  labs(title = "Top 12 discriminating probes (random forest importance)",
       x = "Importance (0-100)", y = "Affymetrix probe ID") +
  theme_portfolio()
```

![](figures/golub-genes-1.png)<!-- -->

``` r
# Direction of effect: mean log10 expression in each class for the top probes
probes <- rownames(top)
data.frame(probe = probes,
           ALL = round(colMeans(train_p[train_y == "ALL", probes]), 2),
           AML = round(colMeans(train_p[train_y == "AML", probes]), 2),
           row.names = NULL)
```

    ##             probe  ALL  AML
    ## 1       M27891_at 2.25 3.68
    ## 2       X95735_at 2.49 3.43
    ## 3       Y12670_at 2.55 3.08
    ## 4       M23197_at 2.21 2.82
    ## 5       U02020_at 2.26 3.06
    ## 6     L09209_s_at 2.56 3.32
    ## 7       M16038_at 2.50 3.19
    ## 8     M98399_s_at 2.08 2.64
    ## 9       X74262_at 3.05 2.37
    ## 10 U50136_rna1_at 2.97 3.39
    ## 11      M55150_at 2.86 3.26
    ## 12      J05243_at 2.83 2.17

Most of the top probes are **higher in AML**. Several are well-known
myeloid markers: **CD33** (`M23197_at`, the target of the AML drug
gemtuzumab ozogamicin), **cystatin C** (`M27891_at`) and **zyxin**
(`X95735_at`), which was one of the strongest discriminators in the
original Golub study. This shows the model is picking up known myeloid
biology rather than noise.

## 7. Harder target: can expression predict sample source (bone marrow vs blood)?

Every training-cohort sample is bone marrow (BM), so this model can’t be
trained on the training cohort alone. Instead I pool all 72 samples, use
the same filtered gene set, and estimate performance with stratified
repeated cross-validation.

``` r
data(Golub_Merge)
all_p   <- log10(clip(t(exprs(Golub_Merge)))[, keep])
src_all <- Golub_Merge$BM.PB
table(src_all)
```

    ## src_all
    ## BM PB 
    ## 62 10

``` r
set.seed(123)
src_ctrl <- trainControl(method = "repeatedcv", number = 5, repeats = 3,
                         classProbs = TRUE, summaryFunction = twoClassSummary)
src_fit <- caret::train(x = all_p, y = src_all, method = "rf", metric = "ROC",
                        trControl = src_ctrl, ntree = 500)
src_cm <- confusionMatrix(src_fit)   # pooled out-of-fold predictions
round(c(CV_ROC = max(src_fit$results$ROC),
        Sens_BM = src_fit$results$Sens[which.max(src_fit$results$ROC)],
        Spec_PB = src_fit$results$Spec[which.max(src_fit$results$ROC)]), 3)
```

    ##  CV_ROC Sens_BM Spec_PB 
    ##   0.865   0.989   0.200

``` r
src_cm
```

    ## Cross-Validated (5 fold, repeated 3 times) Confusion Matrix 
    ## 
    ## (entries are percentual average cell counts across resamples)
    ##  
    ##           Reference
    ## Prediction   BM   PB
    ##         BM 85.2 11.1
    ##         PB  0.9  2.8
    ##                             
    ##  Accuracy (average) : 0.8796

Predicting tissue source is much weaker than predicting disease subtype.
With 62 BM and 10 PB samples, the model labels nearly everything as bone
marrow and catches few blood samples, even though raw accuracy looks
fine because the classes are so unbalanced. Disease subtype leaves a
strong transcriptional signature; sample source mostly doesn’t. On
imbalanced data, ROC, sensitivity and specificity tell you more than
accuracy.

## Takeaways

- After standard preprocessing, 3051 informative genes remain, the same
  number reported by Dudoit *et al.*, which confirms the pipeline
  matches theirs. A **linear SVM** classifies the independent test
  cohort with **94.1% accuracy** (2 errors in 34 patients, both AML
  called as ALL). Specificity is 100% and AML sensitivity is 85.7%. The
  random forest scores 85.3%.
- Filtering genes on the training cohort only, then scoring on a
  separate cohort, keeps the test result fair. Filtering on all 72
  samples would leak information from the test set into the model.
- **Limitations:** the cohorts are small and the arrays are from 1999. A
  modern study would add RNA-seq data and external validation.

**Reference:** Golub TR *et al.* (1999). Molecular classification of
cancer: class discovery and class prediction by gene expression
monitoring. *Science* 286:531–537. · Dudoit S, Fridlyand J, Speed TP
(2002). *JASA* 97:77–87.

    ## Rendered with R 4.5.2 and caret 7.0.1
