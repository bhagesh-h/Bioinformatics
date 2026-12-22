# Degrees of freedom

**In words.** The number of values that are still free to vary once the
quantities you estimated are fixed. Every parameter you estimate from the data
uses one up.

**Formula.** With $n$ observations and $p$ estimated parameters,

$$\text{df} = n - p$$

For the sample variance, the mean is estimated first ($p = 1$), so
$\text{df} = n - 1$, which is why $s^2$ divides by $n - 1$.

**Example.** Three numbers with mean 5: once two are known (4 and 6) the third
must be 5. Only 2 were free.

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), Topics 5, 7, 11; modules `F4`, `07`, `11`.
