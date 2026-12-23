# Topic 45: Longitudinal and time-varying causal inference

**Notebook:** `45` [Python](../../statsPy/notebooks/bioinformatics/45_longitudinal_causal.ipynb) | [R](../../statsR/notebooks/bioinformatics/45_longitudinal_causal.Rmd), step 72 of 74 in the [reading order](../guide/reading-order.md).

## The question

Treatment changes over time, and the thing that drives the next treatment
decision is also affected by the last one. Standard adjustment fails here in a
way that no amount of [covariates](../terms/covariate.md) fixes.

A real case: men with HIV who took zidovudine died 3.6 times as often as others. After correction
for their state at the start it was 2.3 times. With the weights of this topic it was 0.7: the drug
protects.[^zido]

## Key equations

**The time-varying [confounding](../terms/confounder.md) structure.** With treatment $A_t$, confounder
$L_t$ and outcome $Y$:

$$A_0 \rightarrow L_1 \rightarrow A_1 \rightarrow Y, \qquad L_1 \rightarrow Y, \qquad A_0 \rightarrow Y. \tag{45.1}$$

$L_1$ is simultaneously a **confounder** of the $A_1 \to Y$ relationship and a
**[mediator](../terms/mediator.md)** of the $A_0 \to Y$ relationship. Adjusting for it blocks part of
the effect of $A_0$; not adjusting leaves $A_1$ confounded. No single regression
can do both, which is the entire motivation for g-methods.[^daniel] It can be worse than losing a
part of the effect: if something unmeasured changes both $L_1$ and $Y$, then $L_1$ is also a
[collider](../terms/collider.md), and adjusting for it can make a helpful $A_0$ look harmful.

**Marginal structural model.**[^msm] Model the counterfactual mean under a treatment
history $\bar{a}$,

$$\mathbb{E}[Y^{\bar{a}}] = \beta_0 + \beta_1 \operatorname{cum}(\bar{a}), \tag{45.2}$$

and fit it by weighting each subject by the stabilised inverse probability of
their own observed treatment history,

$$SW_i = \prod_{t=0}^{T} \frac{\Pr(A_t = a_{it} \mid \bar{A}_{t-1})}{\Pr(A_t = a_{it} \mid \bar{A}_{t-1}, \bar{L}_t)}. \tag{45.3}$$

where $SW_i$ is subject $i$'s stabilised weight, $t = 0, \dots, T$ the visits,
$A_t$ the treatment at visit $t$, $a_{it}$ the treatment subject $i$ actually
received, $\bar A_{t-1}$ the treatment history before $t$, and $\bar L_t$ the
history of time-varying confounders up to $t$. The denominator is the chance
of the treatment received given everything that drove it; the numerator the
same without the confounders, which keeps the weights near 1.

![Time-varying confounding](../figures/topics/t45_time_varying.png)

*A simulated study where $L_1$ is caused by the first treatment and drives the second. Ignoring $L_1$ and adjusting for it are both [biased](../terms/bias.md); the weighted marginal structural model recovers the truth.*

The weights create a pseudo-population in which $L_t$ no longer predicts $A_t$,
so the confounding is removed without conditioning on the mediator.

Weights multiply across time, so they grow unstable quickly. Report the weight
distribution, and truncate with a stated rule. Truncation gives a more precise answer with a little
more bias.[^cole] The weights also need **positivity**: every patient must have a real chance to get
and not to get the treatment.

**The g-formula** is a second way. Model how treatment changes $L_1$, and how $L_1$ and treatment
change $Y$; then put both together. The weights need a model of the doctor, the g-formula a model
of the patient. If the two answers disagree, one model is wrong.[^daniel]

**Multi-state models.** Generalise survival to several states with transition
intensities

$$\lambda_{gh}(t) = \lim_{\Delta \to 0} \frac{\Pr(X_{t+\Delta} = h \mid X_t = g)}{\Delta}, \tag{45.4}$$

where $X_t$ is the state occupied at time $t$ (for example healthy, relapse,
death), $g$ and $h$ are two states, $\Delta$ (delta) a short time window, and
$\lambda_{gh}(t)$ (lambda) the *transition intensity*, the [hazard](../terms/hazard-and-hazard-ratio.md) (28.4) of
moving from $g$ to $h$.

Transition probabilities come from the Aalen-Johansen [estimator](../terms/estimator.md), the matrix
generalisation of [Kaplan-Meier](../terms/kaplan-meier-curve.md). [Competing risks](../terms/competing-risks.md) (Topic 28) is the special case
with absorbing states and no recovery.[^putter] Count the time in the state in which it was spent:
if the healthy years of patients who relapse later are counted as relapse time, a relapse looks
much safer than it is ([immortal time](../terms/selection-bias-and-immortal-time.md)).[^suissa]

## Decision rules

1. Treatment measured repeatedly plus a confounder affected by prior treatment
   $\rightarrow$ g-methods, not regression adjustment.
2. Always report the stabilised weight distribution and any truncation.
3. Illness-death and recovery processes $\rightarrow$ multi-state, not a
   sequence of separate survival models.
4. As ever, none of this addresses unmeasured confounding. The same is true for patients who are
   lost: weights help only if the reason was measured.[^geng]
5. Write down the trial that you would like to run, and copy it with the data.[^target]

## Why this topic matters

**The decision it supports:** Handle confounders affected by earlier treatment.

**What goes wrong without it:** Biased longitudinal effects.

## Sources

[^zido]: Hernan MA, Brumback B, Robins JM (2000). Marginal structural models to estimate the causal effect of zidovudine on the survival of HIV-positive men. *Epidemiology* 11(5):561-570. [doi](https://doi.org/10.1097/00001648-200009000-00012)
[^daniel]: Daniel RM, Cousens SN, De Stavola BL, Kenward MG, Sterne JAC (2013). Methods for dealing with time-dependent confounding. *Statistics in Medicine* 32(9):1584-1618. [doi](https://doi.org/10.1002/sim.5686)
[^msm]: Robins JM, Hernan MA, Brumback B (2000). Marginal structural models and causal inference in epidemiology. *Epidemiology* 11(5):550-560. [doi](https://doi.org/10.1097/00001648-200009000-00011)
[^cole]: Cole SR, Hernan MA (2008). Constructing inverse probability weights for marginal structural models. *American Journal of Epidemiology* 168(6):656-664. [doi](https://doi.org/10.1093/aje/kwn164)
[^putter]: Putter H, Fiocco M, Geskus RB (2007). Tutorial in biostatistics: competing risks and multi-state models. *Statistics in Medicine* 26(11):2389-2430. [doi](https://doi.org/10.1002/sim.2712)
[^suissa]: Suissa S (2008). Immortal time bias in pharmaco-epidemiology. *American Journal of Epidemiology* 167(4):492-499. [doi](https://doi.org/10.1093/aje/kwm324)
[^geng]: Geng EH, et al. (2012). A causal framework for understanding the effect of losses to follow-up on epidemiologic analyses in clinic-based cohorts: the case of HIV-infected patients on antiretroviral therapy in Africa. *American Journal of Epidemiology* 175(10):1080-1087. [doi](https://doi.org/10.1093/aje/kwr444)
[^target]: Hernan MA, Robins JM (2016). Using big data to emulate a target trial when a randomized trial is not available. *American Journal of Epidemiology* 183(8):758-764. [doi](https://doi.org/10.1093/aje/kwv254)

<!-- BEGIN crossref:nav -->
---

Previous: [Topic 44: Power and design for omics experiments](topic-44-power-and-design-for-omics-experiments.md) | Next: [Topic 46: Model interpretation and pretrained models](topic-46-model-interpretation-and-pretrained-models.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
