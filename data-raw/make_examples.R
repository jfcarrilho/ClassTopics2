## data-raw/make_examples.R
## Regenerates data/ct_example.rda and data/cv_example.rda.
## Run from the package root:  source("data-raw/make_examples.R")

devtools::document()
devtools::install()
library(ClassTopics2)
library(SummarizedExperiment)

## Generate synthetic dataset

se <- generate_CTdata(D_per_class = 100,
                     V = 30,
                     lambda = 1e4,
                     class_spread = 5,
                     seed = 123)

# Remove zero-count columns
zero_cols <- rowSums(assay(se, "counts")) == 0
X <- t(assay(se, "counts"))[, !zero_cols, drop = FALSE]

# ClassTopics model application
ct_example <- ClassTopics(counts = X,
                          response = se@colData$Y,
                          K = 2,
                          iter_warmup = 50,
                          iter_sampling = 50,
                          chains = 2,
                          cores = 2,
                          seed = 123,
                          keep_fit = FALSE)

# cv_ClassTopics model fitting
cv_example <- cv_ClassTopics(counts = X,
                             response = se@colData$Y,
                             K_topics = 2,
                             k_folds = 1,
                             betadir = TRUE,
                             iter_warmup = 50,
                             iter_sampling = 50,
                             chains = 1,
                             cores = 1,
                             seed = 123,
                             keep_fit = FALSE)

stopifnot(validObject(ct_example), validObject(cv_example))
print(format(object.size(ct_example), units = "Kb"))
print(format(object.size(cv_example), units = "Kb"))

usethis::use_data(ct_example, cv_example, compress = "xz", overwrite = TRUE)

