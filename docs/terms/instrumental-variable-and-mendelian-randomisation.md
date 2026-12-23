# Instrumental variable and Mendelian randomisation

**In words.** An instrument is a variable that changes the exposure but
affects the outcome only through the exposure. Genetic variants can serve as
instruments (Mendelian randomisation).

**Formula.** The inverse-variance-weighted estimate from several instruments:

$$\hat\beta_{\mathrm{IVW}} = \frac{\sum_j \hat\beta_{Xj}\hat\beta_{Yj}/\sigma_{Yj}^2}{\sum_j \hat\beta_{Xj}^2/\sigma_{Yj}^2}$$

where $\hat\beta_{Xj}$ and $\hat\beta_{Yj}$ are instrument $j$'s effects on
the exposure and the outcome, and $\sigma_{Yj}$ the standard error of the
latter.

**Example.** Effects on exposure 0.10, 0.20, 0.15 and on outcome 0.05, 0.09,
0.08 give $\hat\beta_{\mathrm{IVW}} = 0.48$.

**Where it appears.** Topics [24](../topics/topic-24-genotypes-gwas-and-statistical-genetics.md), [43](../topics/topic-43-fine-mapping-colocalisation-and-heritability.md) eq. (24.9), (43.7); modules `24`, `43`.
