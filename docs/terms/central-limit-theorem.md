# Central limit theorem

**In words.** The average of many independent values has an approximately
normal distribution, whatever the shape of the values themselves. This is why
methods built on the normal distribution work far more often than the data
look normal.

**Formula.** For independent $Y_1, \dots, Y_n$ with mean $\mu$ and SD
$\sigma$,

$$\frac{\bar Y - \mu}{\sigma/\sqrt{n}} \ \xrightarrow{\ d\ }\ \mathcal{N}(0, 1)\quad \text{as } n \to \infty$$

where $\xrightarrow{d}$ means "its distribution gets closer and closer to".
How large $n$ must be depends on how skewed the data are: modest for
symmetric data, large for very skewed data.

**Picture.** ![Central limit theorem](../figures/glossary/clt.png)

**Where it appears.** [§0.6](../topics/basics-06-estimates-standard-errors-and-why-averaging-works.md), Topic 4; modules `F4`, `04`.
