# Extra R packages, installed in their own image layer after env/r-packages.R
# (so adding them does not reinstall everything else).
#   uwot, Rtsne     UMAP and t-SNE embeddings (Module 52)
#   glmnet          elastic net and penalised Cox models (Module 54)
#   limma, DESeq2   real differential-expression tools, to read their output
#                   next to the hand-built estimators (Module 57); from Bioconductor
options(repos = c(CRAN = Sys.getenv("CRAN", "https://cloud.r-project.org")),
        Ncpus = max(1L, parallel::detectCores()))
cran <- c("uwot", "Rtsne", "glmnet", "BiocManager")
bioc <- c("limma", "DESeq2")
install.packages(cran[!vapply(cran, requireNamespace, logical(1), quietly = TRUE)])
BiocManager::install(bioc[!vapply(bioc, requireNamespace, logical(1), quietly = TRUE)],
                     update = FALSE, ask = FALSE)
missing <- c(cran, bioc)[!vapply(c(cran, bioc), requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Failed to install: ", paste(missing, collapse = ", "))
cat("Extra R packages available.\n")
