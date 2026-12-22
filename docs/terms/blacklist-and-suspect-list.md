# Blacklist and suspect list

**In words.** Lists of genome regions that give high signal in almost
every sequencing experiment, whatever the target: repeats, satellite DNA,
rDNA and similar. Peaks there are artefacts, so the regions are removed
before peaks are called or thresholds are set. ENCODE publishes the
blacklist for ChIP-seq; Nordin et al. (2023) compiled a suspect list for
CUT&RUN from peaks that appear in negative controls.

**Formula.** No formula: a list of regions. Removing them before
estimating a threshold from the control matters, because in
$\widehat{\text{FDR}}(t) = \#\{\text{control} \ge t\} / \#\{\text{target} \ge t\}$
they would inflate the control's count.

**Example.** Forty sticky bins, high in both target and IgG, were all
called by a Poisson test; none was called once the suspect list was
removed.

**Where it appears.** [Topic 58](../topics/topic-58-peaks-cut-and-run-cut-and-tag-and-chip-seq.md), eq. (58.3); module `58`.
