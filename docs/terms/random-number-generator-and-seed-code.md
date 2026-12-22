# Random number generator and seed (code)

**In words.** Simulation needs random numbers. A computer makes them from a
starting value called the *seed*; the same seed always gives the same
"random" numbers, which is what makes a simulation reproducible.

**In code.**

| Python | R |
|---|---|
| `rng = np.random.default_rng(3)` then `rng.normal(0, 1, 5)` | `set.seed(3)` then `rnorm(5, 0, 1)` |

The two languages use different generators, so the same seed gives different
numbers in Python and R. Results agree in *pattern*, not digit for digit.
