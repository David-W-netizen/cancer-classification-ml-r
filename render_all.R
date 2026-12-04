# Re-render both analyses to GitHub-flavoured Markdown (+ figures):  Rscript render_all.R
setwd("analysis")
for (f in c("01_breast_cancer_classifier.Rmd", "02_leukemia_gene_expression.Rmd")) {
  rmarkdown::render(f, quiet = TRUE)
  unlink(sub("Rmd$", "html", f))
}
