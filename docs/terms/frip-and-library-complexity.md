# FRiP and library complexity

**In words.** Two quick quality numbers for ChIP-seq, CUT&RUN and CUT&Tag.
FRiP is the share of fragments that fall in peaks: a failed antibody gives a
small FRiP. Library complexity asks how many different DNA molecules were
sequenced: a library made from too little DNA has many duplicate reads.

**Formula.**

$$\text{FRiP} = \frac{\text{fragments in peaks}}{\text{all mapped fragments}}, \qquad \text{NRF} = \frac{\text{distinct fragment positions}}{\text{all mapped fragments}},$$

and $N$ fragments falling at random on $L$ possible positions leave
$L(1 - e^{-N/L})$ distinct positions on average, so duplicates also arise
by chance where $N$ is close to or above $L$.

**Example.** A site with 300 possible cut positions keeps about 289 of
1,000 fragments after removing duplicates, though all 1,000 were real.
ENCODE examines experiments with FRiP below 1% and aims for NRF above 0.8.

**Where it appears.** [Topic 58](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md), eqs. (58.4)-(58.5); module `58`.
