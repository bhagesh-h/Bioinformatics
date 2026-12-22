# Misclassification

**In words.** Putting a unit in the wrong group: a carrier recorded as a
control, a case recorded as healthy. When the errors do not depend on the
outcome, they pull a group difference toward zero; they do not create one.

**Formula.** If a share $m$ of the people recorded as controls are really
cases, with mean $\mu_{\text{missed}}$, the estimated difference is

$$\hat\Delta = (\mu_{\text{called}} - \mu_0) - m\,(\mu_{\text{missed}} - \mu_0),$$

where $\mu_{\text{called}}$ is the mean of the recorded cases and $\mu_0$
the mean of the true controls.

**Example.** $\mu_{\text{called}} - \mu_0 = 0.37$, $m = 0.08$ and
$\mu_{\text{missed}} - \mu_0 = 0.13$ give $\hat\Delta = 0.37 - 0.08 \times 0.13 = 0.36$.

**Where it appears.** [Topic 53](../topics/topic-53-an-epigenome-wide-association-study-start-to-finish.md), eq. (53.7); module `53`. A
measured value with error is the continuous version
([reliability ratio and attenuation](reliability-ratio-and-attenuation.md)).
