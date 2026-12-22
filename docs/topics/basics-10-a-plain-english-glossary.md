# 0.10 A plain-English glossary

Each term below links to its own page (all of them are listed under
[Terms A-Z](../../README.md#terms-a-z)). Each page adds the formula, a worked example, a picture, and the code in both languages.

| Term | In one sentence | Formula |
|---|---|---|
| **[Population](../terms/population.md)** | Everything you want to conclude about. | $\mu$, eq. (0.4) |
| **[Sample](../terms/sample.md)** | What you actually measured. | $y_1, \dots, y_n$ |
| **[Unit](../terms/unit.md)** | The thing measured, and the thing that must be independent. | $i = 1, \dots, n$ |
| **[Parameter](../terms/parameter.md)** | A fixed unknown number describing the population ($\mu$, $\sigma$). | $\theta$ |
| **[Statistic / estimate](../terms/statistic.md)** | A number computed from your sample ($\bar{y}$, $s$). | $\hat\theta$ |
| **[Estimator](../terms/estimator.md)** | The recipe that produces the [estimate](../terms/estimate.md). | $\hat\theta = g(Y_1, \dots, Y_n)$ |
| **[Mean](../terms/mean.md)** | The average. | eq. (0.1) |
| **[Median](../terms/median.md)** | The middle value; unaffected by extremes. | middle of the sorted values |
| **[Variance](../terms/variance.md)** | Average squared [distance](../terms/distance.md) from the mean. | eqs. (0.11), (0.12) |
| **[Standard deviation (SD)](../terms/standard-deviation.md)** | Typical distance of an *observation* from the mean. | eq. (0.13) |
| **[Standard error (SE)](../terms/standard-error.md)** | Typical distance of an *estimate* from the truth; shrinks as $\sqrt{n}$. | eqs. (0.28), (0.29) |
| **[Distribution](../terms/distribution.md)** | Which values occur and how often. | eq. (0.17) |
| **[Normal distribution](../terms/normal-distribution.md)** | The bell curve; what averages look like ([CLT](../terms/central-limit-theorem.md)). | eq. (0.18) |
| **[Overdispersion](../terms/overdispersion.md)** | More variability than the assumed [model](../terms/model.md) allows. | $\operatorname{Var}(Y) > E[Y]$ |
| **[Independence](../terms/independence-of-observations.md)** | Knowing one observation tells you nothing about another. | eq. (0.7); [covariance](../terms/covariance.md) 0 |
| **[Pseudoreplication](../terms/pseudoreplication.md)** | Counting non-independent measurements as independent. | eq. (0.33) |
| **[Sampling distribution](../terms/sampling-distribution.md)** | How an estimate would vary across repeat experiments. | eq. (0.27) |
| **[Confidence interval](../terms/confidence-interval.md)** | A range consistent with the data; the *procedure* covers the truth 95% of the time. | eqs. (0.34)-(0.36) |
| **[Null hypothesis](../terms/null-and-alternative-hypothesis.md)** | The assumption that nothing is going on. | $H_0$ |
| **[p-value](../terms/p-value.md)** | P(data this extreme \| nothing going on). Not P(nothing going on \| data). | eq. (0.38) |
| **[Type I error](../terms/type-i-error.md)** | False positive; its rate is $\alpha$. | eq. (0.40) |
| **[Type II error](../terms/type-ii-error.md)** | False negative; its rate is $\beta$. | eq. (0.40) |
| **[Power](../terms/power.md)** | $1-\beta$; the chance of detecting a real effect. | eq. (0.40) |
| **[Effect size](../terms/effect-size.md)** | How big the difference is: the thing a p-value does *not* tell you. | $d = (\bar y_B - \bar y_A)/s_p$ |
| **[FWER](../terms/family-wise-error-rate.md)** | [Probability](../terms/probability.md) of *any* false positive across many tests. | eq. (0.39) |
| **[FDR](../terms/false-discovery-rate.md)** | Expected *proportion* of your discoveries that are false. | $E[V/\max(R,1)]$ |
| **[q-value](../terms/q-value.md)** | A p-value adjusted for [multiple testing](../terms/multiple-testing.md) under FDR. | Topic 8 |
| **[Outcome](../terms/outcome.md)** | What you are explaining ($Y$). | eq. (0.43) |
| **[Predictor](../terms/predictor.md) / [covariate](../terms/covariate.md)** | What you explain it with ($X$). | eq. (0.43) |
| **[Confounder](../terms/confounder.md)** | Causes both predictor and outcome: **adjust for it**. | eq. (0.41) |
| **[Mediator](../terms/mediator.md)** | Sits on the path from predictor to outcome: **do not adjust**. | eq. (0.42) |
| **[Collider](../terms/collider.md)** | Caused by both: **adjusting creates false associations**. | Topic 32 |
| **[Coefficient ($\beta$)](../terms/coefficient.md)** | Change in $Y$ per unit of $X$, holding others fixed. | eq. (0.43) |
| **[Residual](../terms/residual.md)** | What the model failed to explain. | $e_i = y_i - \hat y_i$ |
| **[Randomisation](../terms/randomisation.md)** | Assigning treatment by chance; eliminates confounding by design. | $\gamma = 0$ in eq. (0.41) |

<!-- BEGIN crossref:nav -->
---

Previous: [0.9 How statistics connects variables](basics-09-how-statistics-connects-variables.md) | Next: [0.11 Where to go next](basics-11-where-to-go-next.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
