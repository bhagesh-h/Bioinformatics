# Irreproducible discovery rate

**In words.** A way to judge whether two replicates agree, used by ENCODE.
Peaks are ranked in each replicate; real peaks rank high in both, noise
peaks rank at random. A mixture model gives each peak the probability that
it is irreproducible (the local idr), and the IDR of a list is the mean of
those probabilities, as the FDR is the mean of local false discovery
rates.

**Formula.** With $z_{i1}, z_{i2}$ the normal scores of peak $i$'s ranks,

$$\text{idr}_i = \frac{\pi_0 f_0(z_i)}{\pi_0 f_0(z_i) + \pi_1 f_1(z_i)},$$

where $f_1$ is a correlated bivariate normal shifted up (reproducible),
$f_0$ independent standard normals (irreproducible), and $\pi_1 = 1 - \pi_0$
the reproducible share.

**Example.** From 3,000 candidate bins, of which about 10% were true sites,
the mixture estimated a reproducible share of 0.08, and the peaks kept at
IDR 5% were nearly all true sites.

**In code.** The `idr` program (Li et al. 2011) used in the ENCODE
pipelines; the course builds a simplified EM version.

**Where it appears.** [Topic 58](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md), eq. (58.6); module `58`; see also
[false discovery rate](false-discovery-rate.md).
