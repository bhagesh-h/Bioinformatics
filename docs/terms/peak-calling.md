# Peak calling

**In words.** Finding the places along the genome where a ChIP-seq,
CUT&RUN or CUT&Tag sample has more fragments than the background predicts.
Each such place is a peak: a likely binding site of the protein or a
region carrying the histone mark.

**Formula.** Under the null, the count $X_b$ in bin $b$ is Poisson with a
local rate, taken as the largest of the genome-wide rate and the control's
rate in windows around the bin:

$$p_b = P(X_b \ge x_b \mid \lambda_{\text{local}}), \qquad \lambda_{\text{local}} = \max(\lambda_{\text{BG}}, \lambda_{1\text{k}}, \lambda_{5\text{k}}, \lambda_{10\text{k}}),$$

where $x_b$ is the observed count and $\lambda_w$ the control's rate in a
window of $w$ base pairs, scaled to the sample's depth.

**Example.** In a simulated genome with ten copy-number gains, a
genome-wide rate called hundreds of false peaks in the gained blocks; the
local rate called almost none.

**In code.** Python `scipy.stats.poisson.sf(x - 1, rate)`; R
`stats::ppois(x - 1, rate, lower.tail = FALSE)`. Real tools: MACS2 and MACS3,
SEACR for CUT&RUN.

**Where it appears.** [Topic 58](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md), eqs. (58.1)-(58.3); module `58`.
