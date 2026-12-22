# Spike-in normalisation

**In words.** Adding a fixed amount of foreign DNA (or using DNA that comes
along anyway, such as E. coli DNA carried over in CUT&RUN) to every sample,
and scaling each sample by its spike-in reads. It is needed when a
treatment changes the total amount of signal, which normalising by library
size would hide.

**Formula.** The calibrated count of region $r$ is

$$\tilde K_r = \frac{K_r \cdot c}{S}, \qquad \operatorname{SE}(\log \hat S) \approx \frac{1}{\sqrt S},$$

where $K_r$ is the region's count, $S$ the sample's spike-in reads and
$c$ a constant shared by all samples.

**Example.** A treatment that halves a mark everywhere (true log2 fold
change $-1$) shows about $-0.4$ after library-size normalisation and $-1$
after spike-in calibration.

**Where it appears.** [Topic 58](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md), eq. (58.7); module `58`; see also
[normalisation](normalisation.md).
