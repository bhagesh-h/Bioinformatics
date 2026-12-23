# Topic 31: Statistical learning and biomarker prediction

**Notebook:** `31` [Python](../../statsPy/notebooks/core/31_prediction_and_validation.ipynb) | [R](../../statsR/notebooks/core/31_prediction_and_validation.Rmd), step 35 of 74 in the [reading order](../guide/reading-order.md).

## The question

Will this classifier work on the next patient, from the next hospital, on the
next platform? Association and prediction are different objectives with
different validation standards.

## Key equations

**Risk and its decomposition.** For loss $L$ and a fitted $\hat{f}$:

$$R(\hat{f}) = \mathbb{E}_{(X,Y)\sim P}\big[L\big(Y,\hat{f}(X)\big)\big]. \tag{31.1}$$

where $\hat f$ is the fitted prediction rule, $(X, Y)$ a new case drawn from
the population $P$, $L$ the loss (for example $(Y - \hat f(X))^2$, or 0/1 for a
[misclassification](../terms/misclassification.md)), and $R(\hat f)$ the *risk*, the average loss on new data.

For squared error the expected test error at $x_0$ decomposes as

$$\mathbb{E}\big[(y_0-\hat{f}(x_0))^2\big] =
\underbrace{\sigma^2}_{\text{irreducible}} +
\underbrace{\mathrm{Bias}^2\big[\hat{f}(x_0)\big]}_{\text{underfitting}} +
\underbrace{\operatorname{Var}\big[\hat{f}(x_0)\big]}_{\text{overfitting}}, \tag{31.2}$$

![Overfitting](../figures/glossary/overfitting.png)

*A flexible model fits the training data ever better (right, blue) while its error on new data turns up (red): the variance term of (31.2) takes over.*

which is (5.1) plus the noise floor. Regularisation moves you along this
trade-off.

**[Cross-validation](../terms/cross-validation.md).**

$$\widehat{\mathrm{CV}} = \frac{1}{K}\sum_{k=1}^{K}
\frac{1}{|F_k|}\sum_{i\in F_k} L\big(y_i, \hat{f}^{-k}(x_i)\big). \tag{31.3}$$

where $K$ is the number of folds, $F_k$ the set of samples in fold $k$,
$|F_k|$ its size, and $\hat f^{-k}$ the model fitted to all folds except $k$.

$K=5$ or $10$ balances [bias](../terms/bias.md) and [variance](../terms/variance.md); leave-one-out has low bias but high
variance and is unstable for classification. Repeat CV with several random
partitions and report the spread - a single 5-fold CV estimate has substantial
[Monte Carlo](../terms/monte-carlo-simulation.md) noise.

**Nested CV.** If you tune hyperparameters using CV and then report that same CV
score, the score is optimistically biased (you selected on it).[^varma] The outer loop
estimates performance; the inner loop tunes:

$$\widehat{\mathrm{CV}}_{\text{nested}} = \frac{1}{K_{\text{out}}}\sum_{k}
L\Big(y_{F_k},\ \hat{f}^{-k}_{\hat\lambda^{-k}}(x_{F_k})\Big), \tag{31.4}$$

where $\hat\lambda^{-k}$ is tuned *within* the training part of fold $k$ only.

**[Leakage](../terms/data-leakage.md)** means that the test data helped to build the model. Kapoor and
Narayanan (2023) found it in 17 fields of science.[^kapoor] Every learned
transformation must be fitted inside the training fold:

| Step | Leaks if fitted on all data |
|---|---|
| [Normalisation](../terms/normalisation.md) / scaling / [quantile](../terms/quantile.md) | Yes |
| Imputation (Topic 15) | Yes |
| Batch correction (19.2) | Yes |
| Feature selection / filtering by outcome | Yes, severely |
| Hyperparameter tuning | Yes |
| Splitting cells/repeats of one donor across folds | Yes, severely |

The last row deserves emphasis: **group-aware splitting by donor is mandatory**.
Random splitting of a donor's cells puts near-duplicates in both train and test,
and the model memorises the donor. Saeb et al. (2017) found this error in almost half
of the studies they reviewed that used wearable sensors or phones.[^saeb] A classic demonstration of the
feature-selection leak: select the 100 features most correlated with a *random*
outcome using all $n$ samples, then cross-validate - apparent accuracy is far
above 50% on pure noise.[^ambroise] In simulations this leak does more harm than
tuning on the test folds.[^vabalas]

**[Penalised regression](../terms/lasso-and-ridge-regression.md).**

$$\hat{\boldsymbol\beta}_{\text{ridge}} = \arg\min_{\boldsymbol\beta}
\|\mathbf{y}-\mathbf{X}\boldsymbol\beta\|^2 + \lambda\|\boldsymbol\beta\|_2^2
= (\mathbf{X}^\top\mathbf{X}+\lambda\mathbf{I})^{-1}\mathbf{X}^\top\mathbf{y}, \tag{31.5}$$

$$\hat{\boldsymbol\beta}_{\text{lasso}} = \arg\min_{\boldsymbol\beta}
\|\mathbf{y}-\mathbf{X}\boldsymbol\beta\|^2 + \lambda\|\boldsymbol\beta\|_1, \tag{31.6}$$

$$\text{elastic net: } \lambda\Big(\alpha\|\boldsymbol\beta\|_1 + \tfrac{1-\alpha}{2}\|\boldsymbol\beta\|_2^2\Big). \tag{31.7}$$

where $\lambda \ge 0$ is the penalty strength (chosen by cross-validation),
$\|\boldsymbol\beta\|_2^2 = \sum_j \beta_j^2$ the ridge penalty,
$\|\boldsymbol\beta\|_1 = \sum_j |\beta_j|$ the lasso penalty, $\mathbf{I}$ the
identity matrix, and $\alpha \in [0,1]$ the elastic-net mix ($\alpha = 1$ is the
lasso, $\alpha = 0$ ridge).

The $\lambda\mathbf{I}$ in (31.5) makes the inverse exist even when $p>n$ - ridge
always has a solution. Lasso's $\ell_1$ geometry has corners on the axes, which is
why it sets coefficients exactly to zero. **But with correlated features (always,
in omics) lasso selects one member of a correlated group arbitrarily**, so its
selected feature set is unstable across resamples. Elastic net's grouping effect
mitigates this. Never interpret lasso-selected features as "the important genes".
Report how often each gene is chosen in resamples. Published cancer signatures
changed strongly with the patients used to find them.[^eindor][^michiels]

**Discrimination.** ROC-AUC has the same probabilistic reading as (7.7):

$$\mathrm{AUC} = \Pr\big(\hat{s}(X_{\text{case}}) > \hat{s}(X_{\text{control}})\big). \tag{31.8}$$

where $\hat s(X)$ is the model's score for a case, $X_{\text{case}}$ and
$X_{\text{control}}$ a randomly chosen case and control: AUC is the chance the
case gets the higher score.

[AUC](../terms/auc.md) is **prevalence-independent**, which is a virtue for comparing models and a
trap for judging usefulness. With 1% prevalence, an AUC of 0.90 can still give a
positive predictive value below 10%. Report **precision-recall** curves, whose
baseline is the prevalence itself, for imbalanced problems.[^saito]

**[Calibration](../terms/calibration.md)** is separate from discrimination and is checked far less often.[^calster]

$$\text{Brier} = \frac{1}{n}\sum_i (\hat{p}_i - y_i)^2, \tag{31.9}$$

which decomposes (Murphy) into

$$\text{Brier} = \underbrace{\text{reliability}}_{\text{miscalibration, want }0}
- \underbrace{\text{resolution}}_{\text{discrimination, want large}}
+ \underbrace{\text{uncertainty}}_{\bar{p}(1-\bar{p}),\ \text{fixed}}. \tag{31.10}$$

where $\bar p$ is the overall event rate; reliability measures how far
predicted probabilities are from observed frequencies, resolution how much
the observed frequencies differ between prediction groups.

The **calibration slope** is the coefficient from regressing the outcome on the
predicted log-odds:

$$\operatorname{logit}\Pr(Y=1) = a + b\cdot\operatorname{logit}(\hat{p}). \tag{31.11}$$

where $\hat p$ is the model's predicted probability, $a$ the calibration
intercept (0 if predictions are right on average), and $b$ the calibration
slope.

![Calibration, ROC and precision-recall](../figures/topics/t31_calibration_pr.png)

*Left: an overfitted model's predictions are too extreme (slope below 1). Middle and right: the same scores at 1% prevalence give an AUC near 0.9 yet only about one alarm in ten is real.*

$b = 1$ is perfect; $b < 1$ (the usual finding) means predictions are too extreme
- [overfitting](../terms/overfitting.md). $b$ is also the uniform shrinkage factor you should apply.

**Clinical utility.** Net benefit at threshold probability $p_t$:

$$\mathrm{NB}(p_t) = \frac{\mathrm{TP}}{n} - \frac{\mathrm{FP}}{n}\cdot\frac{p_t}{1-p_t}. \tag{31.12}$$

A decision curve[^vickers] plots (31.12) against $p_t$ versus "treat all" and "treat none".
A model can have excellent AUC and still be useless by (31.12).

**Sample size.** Events-per-variable is

$$\mathrm{EPV} = \frac{\text{number of events (the rarer outcome class)}}{\text{number of candidate predictor parameters}} \tag{31.12a}$$

so 40 cases, 60 controls and 8 candidate predictors give $\mathrm{EPV} = 5$.
Heuristics such as EPV $\ge 10$ are crude;
modern approaches target a small expected optimism in the calibration slope and
typically demand far more data than EPV suggests. High-dimensional biomarker
discovery with $n = 60$ and $p = 20{,}000$ will not produce a reliable
predictor, no matter which algorithm is used.

## Decision rules

1. Split by donor/patient, always. Group-aware CV is not optional.
2. Put every learned step inside the fold; build a single pipeline object so
   this is enforced structurally rather than by discipline.
3. Use nested CV (31.4) whenever you tune.
4. Report discrimination **and** calibration **and** (for clinical models)
   net benefit.
5. Distinguish apparent, internally validated, and externally validated
   performance in the text. Only the third tells you about another hospital. In a
   review of 127 new models only 1 in 4 was validated externally, and the median
   AUC then fell by 0.05.[^siontis]

## Why this topic matters

Learn prediction as a separate objective from association testing. A model can contain strongly associated variables yet predict poorly, or predict well using variables that should not receive causal interpretations.

### What it covers

- Training, validation, and test sets.
- Resampling, cross-validation, nested cross-validation, and [bootstrap](../terms/bootstrap.md) validation.
- Leakage through normalization, imputation, feature selection, batch correction, or repeated samples.
- Linear and [logistic regression](../terms/logistic-regression-and-odds-ratio.md) baselines.
- Ridge, lasso, elastic net, and stability selection.
- Trees, forests, boosting, support-vector machines, and neural models.
- Hyperparameter tuning.
- Class imbalance and prevalence shift.
- Discrimination: ROC-AUC and precision-recall.
- Calibration, calibration slope, Brier score, and decision curves.
- Continuous-outcome metrics: RMSE, MAE, and explained variance.
- External, temporal, geographical, and cross-platform validation.
- Model interpretability versus causal interpretation.

### Data to practise on

- Gene-expression disease classifiers.
- Methylation age prediction.
- Multi-omics survival-risk models.
- Cytometry-based response prediction.

### What you should be able to decide

- Split by donor or patient, never randomly across their cells or repeated samples.
- Place every learned preprocessing step inside resampling.
- Choose metrics based on intended use, prevalence, and decision costs.
- Distinguish apparent, internally validated, and externally validated performance.

## Sources

[^varma]: Varma S, Simon R (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics* 7:91. [doi](https://doi.org/10.1186/1471-2105-7-91)
[^kapoor]: Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in machine-learning-based science. *Patterns* 4(9):100804. [doi](https://doi.org/10.1016/j.patter.2023.100804)
[^saeb]: Saeb S, Lonini L, Jayaraman A, Mohr DC, Kording KP (2017). The need to approximate the use-case in clinical machine learning. *GigaScience* 6(5):1-9. [doi](https://doi.org/10.1093/gigascience/gix019)
[^ambroise]: Ambroise C, McLachlan GJ (2002). Selection bias in gene extraction on the basis of microarray gene-expression data. *PNAS* 99(10):6562-6566. [doi](https://doi.org/10.1073/pnas.102102699)
[^vabalas]: Vabalas A, et al. (2019). Machine learning algorithm validation with a limited sample size. *PLoS One* 14(11):e0224365. [doi](https://doi.org/10.1371/journal.pone.0224365)
[^eindor]: Ein-Dor L, et al. (2005). Outcome signature genes in breast cancer: is there a unique set? *Bioinformatics* 21(2):171-178. [doi](https://doi.org/10.1093/bioinformatics/bth469)
[^michiels]: Michiels S, Koscielny S, Hill C (2005). Prediction of cancer outcome with microarrays: a multiple random validation strategy. *Lancet* 365:488-492. [doi](https://doi.org/10.1016/S0140-6736(05)17866-0)
[^saito]: Saito T, Rehmsmeier M (2015). The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLoS One* 10(3):e0118432. [doi](https://doi.org/10.1371/journal.pone.0118432)
[^calster]: Van Calster B, et al. (2019). Calibration: the Achilles heel of predictive analytics. *BMC Medicine* 17:230. [doi](https://doi.org/10.1186/s12916-019-1466-7)
[^vickers]: Vickers AJ, Elkin EB (2006). Decision curve analysis: a novel method for evaluating prediction models. *Medical Decision Making* 26(6):565-574. [doi](https://doi.org/10.1177/0272989X06295361)
[^siontis]: Siontis GCM, et al. (2015). External validation of new risk prediction models is infrequent and reveals worse prognostic discrimination. *Journal of Clinical Epidemiology* 68(1):25-34. [doi](https://doi.org/10.1016/j.jclinepi.2014.09.007)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 28: Time-course, longitudinal, and survival data](topic-28-time-course-longitudinal-and-survival-data.md) | Next: [Topic 52: Trees, forests, embeddings and NMF](topic-52-trees-forests-embeddings-and-nmf.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
