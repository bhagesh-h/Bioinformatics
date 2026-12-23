# Bonferroni correction

**In words.** The simplest way to control the family-wise error rate: test
each hypothesis at $\alpha/G$.

**Formula.** Reject hypothesis $g$ if $p_g \le \alpha/G$, which guarantees
$\mathrm{FWER} \le \alpha$.

**Example.** $G = 20{,}000$ genes, $\alpha = 0.05$: threshold $2.5 \times 10^{-6}$.

**Where it appears.** [Topic 8](../topics/topic-8-multiple-testing-and-selective-inference.md) eq. (8.3); module `08`.
