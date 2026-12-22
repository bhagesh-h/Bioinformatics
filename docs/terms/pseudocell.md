# Pseudocell

**In words.** The average of a small random group of cells from one donor
and one cell type, used instead of single cells to train clocks or other
predictors on sparse single-cell data. Many pseudocells are drawn per
donor; they share the donor's own deviation, so they are not independent
samples.

**Formula.** The mean of $c$ cells of one donor has variance

$$\operatorname{Var}(\bar y) = \sigma^2_{\text{donor}} + \frac{\sigma^2_{\text{cell}}}{c},$$

where $\sigma^2_{\text{donor}}$ is the between-donor variance and
$\sigma^2_{\text{cell}}$ the between-cell variance within a donor.

**Example.** A clock tested on pseudocells of donors also used in training
had a median error near 1 year; tested on new donors, 7 to 10 years.

**Where it appears.** [Topic 59](../topics/topic-59-where-clock-signal-comes-from-and-clocks-measured-over-time.md), eq. (59.7); module `59`; see also
[pseudobulk](pseudobulk.md) and [pseudoreplication](pseudoreplication.md).
