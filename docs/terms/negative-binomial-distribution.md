# Negative binomial distribution

**In words.** A count distribution for when the Poisson's "variance equals
mean" is too strict. It is what you get if each sample has its *own* Poisson
rate, and those rates themselves vary from sample to sample, which is exactly
what happens with biological replicates: two mice do not express a gene at
the same level. The extra spread is controlled by one number, the
*dispersion* $\phi$.

**Formula.** In the (mean, dispersion) form used throughout genomics,

$$\Pr(Y = k) = \frac{\Gamma(k + r)}{\Gamma(r)\,k!}\left(\frac{r}{r + \mu}\right)^{r}\left(\frac{\mu}{r + \mu}\right)^{k},\qquad r = \frac{1}{\phi},\quad k = 0, 1, 2, \dots$$

$$\mathbb{E}[Y] = \mu,\qquad \operatorname{Var}(Y) = \mu + \phi\,\mu^{2}$$

where $\mu$ ("mu") is the mean count, $\phi$ ("phi") the dispersion ($\phi = 0$
gives back the Poisson), $r = 1/\phi$ is called the *size*, and $\Gamma$ is the
gamma function, which extends the factorial to non-whole numbers:
$\Gamma(r) = (r-1)!$ when $r$ is a whole number.

**Where the extra variance comes from.** Let each sample's true rate
$\Lambda$ vary according to a [gamma distribution](gamma-distribution.md) with
mean $\mu$ and variance $\phi\mu^2$, and let the count given that rate be
Poisson. Then

$$Y \mid \Lambda \sim \text{Poisson}(\Lambda),\quad \Lambda \sim \text{Gamma}\Big(\text{shape } r,\ \text{scale } \tfrac{\mu}{r}\Big) \ \Longrightarrow\ Y \sim \text{NB}(\mu, \phi)$$

$$\operatorname{Var}(Y) = \underbrace{\mathbb{E}[\operatorname{Var}(Y \mid \Lambda)]}_{\mu\ \text{(Poisson noise)}} + \underbrace{\operatorname{Var}(\mathbb{E}[Y \mid \Lambda])}_{\phi\mu^2\ \text{(biological variation)}}$$

where "$\sim$" means "is distributed as" and "$\mid \Lambda$" means "for a
given value of the rate $\Lambda$" (capital "lambda").

**Example.** A gene with mean $\mu = 10$ reads and dispersion $\phi = 0.5$
($r = 2$). Variance $= 10 + 0.5 \times 10^2 = 60$, so SD $\approx 7.7$; a
Poisson with the same mean would have SD $\approx 3.2$. The chance of seeing
zero reads is $\left(\frac{2}{12}\right)^2 = 0.028$ under the negative binomial,
against $e^{-10} = 0.000045$ under the Poisson: 600 times more zeros, with no
"dropout" needed to explain them.

**Picture.** ![Negative binomial vs Poisson](../figures/glossary/negative_binomial.png)

**In code.** The two languages parameterise it differently, which is a common
source of bugs:

| | Python | R |
|---|---|---|
| probability of $k$ | `st.nbinom.pmf(k, r, r / (r + mu))` | `dnbinom(k, size = r, mu = mu)` |
| random draws | `rng.negative_binomial(r, r / (r + mu), n)` | `rnbinom(n, size = r, mu = mu)` |

Python's `scipy` and `numpy` use `(n, p)` with `n` $= r$ and `p` $= r/(r+\mu)$;
R accepts the mean directly through `mu =`. In both, $r = 1/\phi$.

**Where it appears.** [§0.5](../topics/basics-05-distributions.md), eqs. (0.21)-(0.22), Topics 4, 13, 20, 21, 42; modules `F3`, `04`, `13`, `20`, `21`, `42`.
