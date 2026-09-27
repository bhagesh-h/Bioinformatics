# Tested versions

Every module (plain and with solutions enabled) and every notebook in this
repository was last executed inside the two Docker images with the versions
below. Newer versions should work; if a number printed by a module differs
slightly from the text, a changed library default or random-number stream is
the usual reason.

## Python image `learn-stats-py:1.0` (`docker/Dockerfile.python`)

| Package | Version |
|---|---|
| Python | 3.12.14 |
| numpy | 2.5.3 |
| scipy | 1.18.1 |
| pandas | 2.3.3 |
| matplotlib | 3.11.2 |
| seaborn | 0.13.2 |
| statsmodels | 0.15.0 |
| scikit-learn | 1.9.1 |
| lifelines | 0.30.3 |
| jupytext | 1.19.5 |
| nbconvert | 7.17.1 |
| nbclient | 0.11.0 |
| ipykernel | 6.31.0 |

## R image `learn-stats-r:1.0` (`docker/Dockerfile.r`)

| Package | Version |
|---|---|
| R | 4.5.2 |
| lme4 | 2.0.1 |
| survival | 3.8.3 |
| MASS | 7.3.65 |
| mgcv | 1.9.3 |
| nlme | 3.1.168 |
| boot | 1.3.32 |
| cluster | 2.1.8.1 |
| Matrix | 1.7.4 |
| knitr | 1.51 |
| rmarkdown | 2.30 |
| ggplot2 | 4.0.2 |

## Reproducing

- Docker (recommended): see README section 3.
- pip: `pip install -r env/requirements.txt` (Python track only).
- R: `Rscript env/r-packages.R` installs the R packages.
- conda (both tracks): `conda env create -f env/environment.yml`.
