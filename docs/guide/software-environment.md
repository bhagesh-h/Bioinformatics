# The software environment

| File | What it sets |
|---|---|
| `env/requirements.txt` | Python packages, each with a lower bound and a comment |
| `env/r-packages.R` | the main R packages; the build fails if any is missing |
| `env/r-packages-extra.R` | extra R packages in their own layer (UMAP, t-SNE, glmnet, limma, DESeq2) |
| `docker/Dockerfile.python`, `docker/Dockerfile.r`, `docker/Dockerfile.rstudio` | the images |

```bash
docker build -t learn-stats-py:1.0 -f docker/Dockerfile.python .
docker build -t learn-stats-r:1.0  -f docker/Dockerfile.r      .
```

The R image starts from `rocker/r-ver`, which pins a dated CRAN snapshot.
Every module sets its own random seed. Conda users can try
`conda env create -f env/environment.yml`; exact numbers may then differ
slightly.
