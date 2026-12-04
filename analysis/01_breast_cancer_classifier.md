Breast cancer diagnosis from cell-nucleus features: comparing four
classifiers
================
David Wisnieski

- [Question](#question)
- [1. Load and inspect](#1-load-and-inspect)
- [2. Train / validation split](#2-train--validation-split)
- [3. Exploratory look: is the signal
  there?](#3-exploratory-look-is-the-signal-there)
- [4. Compare four algorithms with 10-fold
  cross-validation](#4-compare-four-algorithms-with-10-fold-cross-validation)
- [5. Evaluate the best model on the held-out validation
  set](#5-evaluate-the-best-model-on-the-held-out-validation-set)
- [6. Which features drive the
  prediction?](#6-which-features-drive-the-prediction)
- [Takeaways](#takeaways)

## Question

Can routine measurements of cell nuclei from a fine-needle aspirate
(radius, texture, concavity and so on) tell **malignant** from
**benign** breast masses, and which kind of model does it best?

**Data:** Wisconsin Diagnostic Breast Cancer dataset (UCI). It has 569
patients and 30 numeric features computed from digitised images, with a
confirmed diagnosis for each patient (`data/wdbc.csv`).

## 1. Load and inspect

``` r
library(caret)
library(ggplot2)

# Read the data; diagnosis is the outcome (B = benign, M = malignant)
wbcd <- read.csv("../data/wdbc.csv")
wbcd$diagnosis <- factor(wbcd$diagnosis, levels = c("B", "M"))
dim(wbcd)
```

    ## [1] 569  31

``` r
# Class balance: about 63% benign / 37% malignant, so accuracy alone can mislead
round(prop.table(table(wbcd$diagnosis)) * 100, 1)
```

    ## 
    ##    B    M 
    ## 62.7 37.3

## 2. Train / validation split

``` r
set.seed(7)
# Stratified 80/20 split keeps the B/M ratio identical in both sets
index      <- createDataPartition(wbcd$diagnosis, p = 0.80, list = FALSE)
training   <- wbcd[index, ]
validation <- wbcd[-index, ]
c(train = nrow(training), validation = nrow(validation))
```

    ##      train validation 
    ##        456        113

## 3. Exploratory look: is the signal there?

A PCA on the scaled features shows how separable the two classes are
before any model is fitted.

``` r
pca <- prcomp(training[, -1], center = TRUE, scale. = TRUE)
var_expl <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
pcs <- data.frame(pca$x[, 1:2], diagnosis = training$diagnosis)

ggplot(pcs, aes(PC1, PC2, colour = diagnosis, shape = diagnosis)) +
  geom_point(size = 2.2, alpha = 0.85) +
  scale_colour_manual(values = class_cols, labels = c(B = "Benign", M = "Malignant")) +
  scale_shape_manual(values = c(B = 16, M = 17), labels = c(B = "Benign", M = "Malignant")) +
  labs(title = "PCA of 30 nucleus features (training set)",
       x = paste0("PC1 (", var_expl[1], "% variance)"),
       y = paste0("PC2 (", var_expl[2], "% variance)"), colour = NULL, shape = NULL) +
  theme_portfolio()
```

![](figures/bc-pca-1.png)<!-- -->

PC1 alone separates most malignant from benign cases, so a strong
classifier is realistic.

## 4. Compare four algorithms with 10-fold cross-validation

``` r
# Same folds for every model so the comparison is fair
set.seed(7)
folds   <- createFolds(training$diagnosis, k = 10, returnTrain = TRUE)
control <- trainControl(method = "cv", index = folds)
metric  <- "Accuracy"
pre     <- c("center", "scale")   # distance/kernel models need scaled inputs

# caret::train, because other packages (generics, via Bioconductor) also export a train()
fit.lda <- caret::train(diagnosis ~ ., data = training, method = "lda",       metric = metric, trControl = control, preProcess = pre)
fit.knn <- caret::train(diagnosis ~ ., data = training, method = "knn",       metric = metric, trControl = control, preProcess = pre)
fit.svm <- caret::train(diagnosis ~ ., data = training, method = "svmRadial", metric = metric, trControl = control, preProcess = pre)
fit.rf  <- caret::train(diagnosis ~ ., data = training, method = "rf",        metric = metric, trControl = control)

results <- resamples(list(LDA = fit.lda, kNN = fit.knn, SVM = fit.svm, RF = fit.rf))
summary(results)$statistics$Accuracy[, c("Min.", "Mean", "Max.")]
```

    ##          Min.      Mean Max.
    ## LDA 0.8666667 0.9471498    1
    ## kNN 0.8888889 0.9625121    1
    ## SVM 0.9111111 0.9735749    1
    ## RF  0.9111111 0.9536715    1

``` r
acc <- results$values[, grep("Accuracy", names(results$values))]
names(acc) <- sub("~Accuracy", "", names(acc))
acc_long <- stack(acc)
acc_long$ind <- reorder(acc_long$ind, acc_long$values, mean)

ggplot(acc_long, aes(values, ind)) +
  geom_point(colour = class_cols[["B"]], alpha = 0.5, size = 2,
             position = position_jitter(height = 0.12, seed = 1)) +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 3.5,
               fill = class_cols[["M"]], colour = "white") +
  labs(title = "10-fold CV accuracy by model (diamond = mean)", x = "Accuracy", y = NULL) +
  theme_portfolio()
```

![](figures/bc-cv-plot-1.png)<!-- -->

## 5. Evaluate the best model on the held-out validation set

``` r
cv_means <- sapply(acc, mean)
best_name <- names(which.max(cv_means))
best_fit  <- list(LDA = fit.lda, kNN = fit.knn, SVM = fit.svm, RF = fit.rf)[[best_name]]
best_name
```

    ## [1] "SVM"

``` r
# Malignant is the clinically important class, so it is the "positive" class
pred <- predict(best_fit, validation)
cm <- confusionMatrix(pred, validation$diagnosis, positive = "M")
cm$table
```

    ##           Reference
    ## Prediction  B  M
    ##          B 70  0
    ##          M  1 42

``` r
round(cm$overall[c("Accuracy", "Kappa")], 3)
```

    ## Accuracy    Kappa 
    ##    0.991    0.981

``` r
round(cm$byClass[c("Sensitivity", "Specificity", "Pos Pred Value", "Neg Pred Value")], 3)
```

    ##    Sensitivity    Specificity Pos Pred Value Neg Pred Value 
    ##          1.000          0.986          0.977          1.000

## 6. Which features drive the prediction?

``` r
imp <- varImp(fit.rf)$importance
imp <- head(imp[order(-imp$Overall), , drop = FALSE], 10)
imp$feature <- reorder(gsub("_", " ", rownames(imp)), imp$Overall)

ggplot(imp, aes(Overall, feature)) +
  geom_col(fill = class_cols[["B"]], width = 0.6) +
  labs(title = "Top 10 features (random forest importance, scaled 0-100)", x = "Importance", y = NULL) +
  theme_portfolio()
```

![](figures/bc-importance-1.png)<!-- -->

Two groups of features dominate. **Shape irregularity** comes first
(*concave points*, *concavity*), then **nucleus size** (*radius*,
*area*, *perimeter*). This fits the pathology, where malignant nuclei
are larger and have more indented, irregular outlines.

## Takeaways

- Every model reaches at least 94.7% mean cross-validated accuracy. The
  **SVM** model is best at 97.4%.
- On 113 held-out patients it scores **99.1% accuracy**, with **100%
  sensitivity** for malignancy and 98.6% specificity. In a screening
  setting, sensitivity (missed cancers) is the number that matters most.
- **Limitations:** the dataset is small and comes from a single
  institution, and the validation set is only 113 patients, so the
  confidence interval is wide (95.2-100.0%). External validation would
  be needed before any clinical use.

<!-- -->

    ## Rendered with R 4.5.2 and caret 7.0.1
