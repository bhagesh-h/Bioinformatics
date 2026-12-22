# Notation

| Symbol | Meaning |
|---|---|
| $n$ | Number of independent experimental units (**not** number of cells or reads) |
| $p$ | Number of parameters in a model; also number of predictors |
| $G$ | Number of features (genes, CpGs, proteins, taxa, variants) tested |
| $i, j$ | Index over units $i = 1,\dots,n$ and features $g = 1,\dots,G$ |
| $Y, y$ | Random outcome variable; its realised value |
| $\mathbf{y}$ | The $n \times 1$ outcome vector |
| $\mathbf{X}$ | The $n \times p$ design matrix |
| $\boldsymbol\beta$ | The $p \times 1$ coefficient vector; $\hat{\boldsymbol\beta}$ its estimate |
| $\boldsymbol\varepsilon$ | Residual/error vector |
| $\theta$ | A generic parameter; $\hat\theta$ a generic estimator |
| $\mathbb{E}[\cdot]$, $\operatorname{Var}(\cdot)$ | Expectation and variance |
| $\operatorname{Cov}(\cdot,\cdot)$ | Covariance |
| $\sim$ | "is distributed as" |
| $\mathcal{N}(\mu, \sigma^2)$ | Normal with mean $\mu$, variance $\sigma^2$ |
| $\stackrel{d}{\to}$ | Convergence in distribution |
| $\ell(\theta)$ | Log-likelihood $\log L(\theta)$ |
| $\mathcal{I}(\theta)$ | Fisher information |
| $\mathbf{I}_n$ | $n \times n$ identity matrix |
| $\mathbf{1}_n$ | $n \times 1$ vector of ones |
| $\|\mathbf{v}\|$ | Euclidean norm $\sqrt{\mathbf{v}^\top\mathbf{v}}$ |
| $\mathbb{1}\{A\}$ | Indicator: 1 if $A$ is true, 0 otherwise |
| $\alpha$ | Type I error rate; $1-\beta$ is power |
| $\text{logit}(\pi)$ | $\log\!\big(\pi/(1-\pi)\big)$ |

**Vectors are columns.** $\mathbf{x}^\top\mathbf{y}$ is a scalar (inner product);
$\mathbf{x}\mathbf{y}^\top$ is a matrix (outer product). Getting this wrong is
the commonest source of dimension errors in omics code.
