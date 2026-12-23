# Beta value and M-value

**In words.** Two scales for DNA methylation. The *beta value* is the fraction
of copies methylated (0 to 1), easy to read but with unequal variance near 0
and 1. The *M-value* is its log-odds, better behaved for statistics.

**Formula.**

$$\beta = \frac{M_{\text{int}}}{M_{\text{int}} + U_{\text{int}} + \alpha},\qquad M = \log_2\frac{\beta}{1 - \beta}$$

where $M_{\text{int}}$ and $U_{\text{int}}$ are the methylated and
unmethylated signal intensities and $\alpha$ is a small offset (commonly 100)
that stabilises the ratio when both are low.

**Example.** $\beta = 0.8$ gives $M = \log_2 4 = 2$; $\beta = 0.5$ gives $M = 0$.

**Where it appears.** [Topic 23](../topics/topic-23-dna-methylation-and-epigenomics.md) eq. (23.1); module `23`.
