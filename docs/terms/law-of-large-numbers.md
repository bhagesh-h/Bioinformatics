# Law of large numbers

**In words.** The average of many independent draws gets closer and closer to
the [expected value](expected-value.md). It is why larger samples give better
estimates.

**Formula.**

$$\bar{Y}_n = \frac{1}{n}\sum_{i=1}^{n} Y_i \ \longrightarrow\ \mu \quad \text{as } n \to \infty$$

where $Y_1, \dots, Y_n$ are independent draws with mean $\mu$, and the arrow
means "gets arbitrarily close to".

**Picture.** ![Law of large numbers](../figures/glossary/probability.png)

**Where it appears.** [§0.4](../topics/basics-04-probability-from-scratch.md), §0.6; modules `F2`, `F4`.

---

# 4. Distributions: the shapes data come in

A [random variable](random-variable.md) has a whole range of possible values.
A distribution says how likely each one is. Recognising which shape your data
should have is what lets you pick the right model later: counts are not
bell curves, proportions are bounded, survival times are skewed.
