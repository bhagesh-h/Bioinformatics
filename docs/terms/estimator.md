# Estimator

**In words.** The *recipe* that turns data into a guess: "take the average".
Properties such as bias and standard error belong to the recipe, because they
describe how it behaves across all the samples you might have drawn.

**Formula.** A function of the data, written with a hat over the parameter it
targets:

$$\hat\theta = g(Y_1, \dots, Y_n)$$

where $g$ is the recipe and $Y_1, \dots, Y_n$ the (random) observations.

**Where it appears.** [§0.6](../topics/basics-06-estimates-standard-errors-and-why-averaging-works.md); module `F4`.
