# Install everything needed to re-run both analyses:  Rscript install.R
options(repos = c(CRAN = "https://cloud.r-project.org"))
cran <- c("caret", "randomForest", "kernlab", "e1071", "MASS", "ggplot2", "rmarkdown", "knitr", "pROC")
install.packages(setdiff(cran, rownames(installed.packages())))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("Biobase", "golubEsets"), ask = FALSE, update = FALSE)
