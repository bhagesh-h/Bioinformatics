#!/usr/bin/env python3
"""Link terms in the topic pages and the modules to their term pages.

Rule: on every topic page (docs/topics/*.md) the FIRST plain-text use of a
term becomes a link to its page in docs/terms/, unless that page already
links to it. Very common words (sample, mean, model, ...) are linked only on
the Part 0 pages ("0.x ..."), where they are taught.

Text inside maths, code, links, headings, footnotes and HTML comments is
never touched, so the script is safe to re-run; a second run changes nothing.
tools/check_docs.py runs it in --check mode to keep links complete.

    python3 tools/link_glossary.py           # rewrite the topic pages in place
    python3 tools/link_glossary.py --check   # exit 1 if links are missing
    python3 tools/link_glossary.py --list    # print every link it would add
    python3 tools/link_glossary.py --modules          # also link terms in the
    python3 tools/link_glossary.py --modules --check  # module notebooks' prose

In the modules (statsPy/**/*.py, statsR/**/*.R) only markdown is touched:
jupytext markdown cells in Python, `#'` lines in R. The first use of each term
in a module is linked (common words only in the foundations track).
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOPICS = os.path.join(ROOT, "docs", "topics")
TERMS = os.path.join(ROOT, "docs", "terms")

# heading -> regex of the words that mean it. (?-i:...) marks case-sensitive
# acronyms. Headings not listed use their own lowercased text (plural allowed).
PATTERNS = {
    "Statistic": r"statistic",
    "Variant allele fraction": r"variant allele fractions?|(?-i:VAF)",
    "Misclassification": r"misclassif(?:ication|ied)",
    "Sample overlap": r"sample overlap|(?:people|participants) (?:are )?shared|shared (?:people|participants)",
    "Frisch-Waugh-Lovell theorem": r"Frisch-Waugh-Lovell(?: theorem)?",
    "eQTM and mQTL": r"(?-i:eQTMs?|mQTLs?)",
    "Peak calling": r"peak call(?:ing|ers?|ed)",
    "Blacklist and suspect list": r"blacklists?|suspect lists?",
    "FRiP and library complexity": r"(?-i:FRiP)|library complexity",
    "Irreproducible discovery rate": r"irreproducible discovery rate|(?-i:IDR)",
    "Spike-in normalisation": r"spike-in (?:normali[sz]ation|calibration)|spike-ins?",
    "Simes' method": r"simes(?:'s?)? (?:method|combin\w*|p-values?)|(?-i:Simes)",
    "Epigenetic drift": r"epigenetic drift",
    "Variably methylated position": r"variably methylated positions?|(?-i:VMPs?)",
    "Breusch-Pagan test": r"breusch-pagan(?: tests?)?",
    "Pseudocell": r"pseudo-?cells?",
    "16S rRNA gene": r"16S(?: rRNA)? genes?",
    "Operational taxonomic unit": r"operational taxonomic units?|(?-i:OTUs?)",
    "Amplicon sequence variant": r"amplicon sequence variants?|(?-i:ASVs?)",
    "Chimeric sequence": r"chimeric sequences?|chimeras?",
    "Negative control": r"negative control (?:samples?|tubes?)|(?<=\bsequence )negative controls",
    "UniFrac": r"(?-i:UniFrac)",
    "k-mer": r"(?-i:k-mers?)",
    "Sequencing coverage": r"sequencing coverage",
    "Metagenome-assembled genome": r"metagenome-assembled genomes?|(?-i:MAGs?)",
    "Genetic interaction score": r"genetic interaction(?: scores?| screens?)?",
    "Normalised enrichment score": r"normali[sz]ed enrichment scores?|(?-i:NES)",                # singular only: "statistics" is the field
    "AIC and BIC": r"(?-i:AIC|BIC)",
    "Mixture model and EM": r"mixture models?|(?-i:EM) algorithm",
    "Four-parameter logistic curve": r"four-parameter logistic(?: curve)?",
    "Delta-delta Ct": r"delta-delta[ -]?ct",
    "Wilcoxon signed-rank test": r"(?:wilcoxon )?signed-rank tests?",
    "McNemar's test": r"mcnemar(?:'s)? tests?",
    "Friedman test": r"friedman(?:'s)? tests?",
    "Dunn's test": r"dunn(?:'s)? tests?",
    "Proportional-odds model": r"proportional-odds models?",
    "Hidden Markov model": r"hidden markov models?",
    "Non-negative matrix factorisation": r"non-negative matrix factori[sz]ation",
    "Kullback-Leibler divergence": r"kullback-leibler divergence|(?-i:KL) divergence",
    "Gompertz model": r"gompertz (?:model|hazard)s?",
    "Random forest": r"random forests?",
    "Sobel test": r"sobel tests?",
    "Wald ratio": r"wald ratios?",
    "Trend test": r"(?:cochran-armitage )?trend tests?",
    "Sign test": r"sign tests?",
    "Unit of replication": r"units? of replication|experimental units?",
    "Simple random sample": r"simple random sampl(?:e|es|ing)",
    "Compositional data": r"compositional(?: data)?",
    "Confounder": r"confounders?|confounding",
    "Mediator": r"mediators?|mediation",
    "Collider": r"colliders?",
    "Covariate": r"covariates?",
    "Independence of observations": r"independent observations|independence",
    "Pseudoreplication": r"pseudoreplicat(?:ion|ed)",
    "Quantile": r"quantiles?",
    "Range and interquartile range": r"interquartile range|(?-i:IQR)",
    "Variance": r"variances?",
    "Standard deviation": r"standard deviations?",
    "Coefficient of variation": r"coefficients? of variation",
    "Skewness": r"skewness|skewed",
    "Outlier": r"outliers?",
    "Log transform": r"log[- ]transform(?:ed|ation|s)?",
    "Fold change and log fold change": r"log[- ]?2? fold[- ]changes?|fold[- ]changes?|(?-i:LFCs?)",
    "Histogram": r"histograms?",
    "Box plot": r"box[- ]?plots?",
    "Scatter plot": r"scatter[- ]?plots?",
    "Covariance": r"covariances?",
    "Correlation": r"(?<!intraclass )(?<!rank )correlations?",
    "Rank correlation": r"rank correlations?|Spearman(?:'s)?(?: correlation)?",
    "Independent events": r"independent events",
    "Conditional probability": r"conditional probabilit(?:y|ies)",
    "Bayes' theorem": r"Bayes' (?:theorem|rule)",
    "Random variable": r"random variables?",
    "Expected value": r"expected values?|expectations?",
    "Law of large numbers": r"law of large numbers",
    "Bernoulli distribution": r"Bernoulli",
    "Binomial distribution": r"(?<!negative )(?<!beta-)binomial(?!-)",
    "Poisson distribution": r"Poisson",
    "Negative binomial distribution": r"negative[- ]binomial|(?-i:NB)",
    "Overdispersion": r"overdispers(?:ion|ed)",
    "Dispersion": r"dispersion",
    "Normal distribution": r"normal distributions?|Gaussian",
    "Standard normal and z-score": r"z-scores?|standard normal",
    "Log-normal distribution": r"log-?normal",
    "Uniform distribution": r"uniform(?: distribution)?",
    "Exponential distribution": r"exponential distribution",
    "Gamma distribution": r"gamma distribution",
    "Beta distribution": r"beta distribution",
    "Beta-binomial distribution": r"beta-binomial",
    "Multinomial distribution": r"multinomial",
    "Hypergeometric distribution": r"hypergeometric",
    "t distribution": r"(?-i:t)[- ]distributions?",
    "Chi-square distribution": r"chi-squared?(?: distribution)?",
    "F distribution": r"(?-i:F)[- ]distributions?",
    "Zero-inflation": r"zero[- ]inflat(?:ion|ed)",
    "Estimand": r"estimands?",
    "Estimator": r"estimators?",
    "Bias": r"bias(?:ed)?",
    "Sampling distribution": r"sampling distributions?",
    "Standard error": r"standard errors?",
    "Central limit theorem": r"central limit theorem|(?-i:CLT)",
    "Degrees of freedom": r"degrees of freedom",
    "Confidence interval": r"confidence intervals?",
    "Bootstrap": r"bootstrap(?:ped|ping|s)?",
    "Effect size": r"effect sizes?",
    "Mean squared error": r"mean squared error|(?-i:MSE)",
    "Likelihood and maximum likelihood": r"maximum likelihood|likelihoods?",
    "Null and alternative hypothesis": r"null hypothes[ie]s|alternative hypothes[ie]s",
    "Test statistic": r"test statistics?",
    "p-value": r"p-values?",
    "Significance level": r"significance levels?",
    "Type I error": r"type I errors?",
    "Type II error": r"type II errors?",
    "Power": r"(?<!soft-thresholding )power(?!-law| law)",
    "One-sided and two-sided tests": r"(?:one|two)-sided",
    "t-test": r"(?-i:t)-tests?",
    "Mann-Whitney test": r"Mann-Whitney(?: test)?|Wilcoxon rank-sum(?: test)?",
    "Permutation test": r"permutation tests?|permutations?",
    "Multiple testing": r"multiple testing|multiple comparisons",
    "Family-wise error rate": r"family-?wise error rate|(?-i:FWER)",
    "Bonferroni correction": r"Bonferroni(?: correction)?",
    "False discovery rate": r"false discovery rates?|(?-i:FDR)",
    "False discovery proportion": r"false discovery proportion|(?-i:FDP)",
    "Benjamini-Hochberg": r"Benjamini-Hochberg|(?-i:BH)",
    "q-value": r"q-values?",
    "Linear regression": r"linear regressions?|linear models?",
    "Residual": r"residuals?",
    "Design matrix": r"design matri(?:x|ces)",
    "Least squares": r"least[- ]squares",
    "Interaction": r"interactions?",
    "ANOVA": r"(?-i:ANOVA)",
    "Contrast": r"(?<!in )(?<!by )contrasts?",
    "Generalised linear model": r"generali[sz]ed linear models?|(?-i:GLMs?)",
    "Link function": r"link functions?",
    "Logistic regression and odds ratio": r"logistic regressions?|odds ratios?",
    "Offset": r"offsets?",
    "Mixed model": r"mixed(?:-effects)? models?",
    "Intraclass correlation": r"intraclass correlations?|(?-i:ICC)",
    "Design effect": r"design effects?",
    "Shrinkage and empirical Bayes": r"empirical Bayes|shrinkage|shrunk(?:en)?",
    "Principal component analysis": r"principal component analysis|(?-i:PCA)",
    "Clustering": r"clustering",
    "Embedding": r"embeddings?",
    "Batch effect": r"batch effects?",
    "Normalisation": r"normali[sz]ation",
    "Censoring": r"censor(?:ing|ed)",
    "Hazard and hazard ratio": r"hazard ratios?|hazards?",
    "Kaplan-Meier curve": r"Kaplan-Meier(?: curves?| estimator)?",
    "Randomisation": r"randomi[sz]ation|randomi[sz]ed",
    "Propensity score": r"propensity scores?",
    "Selection bias and immortal time": r"selection bias|immortal[- ]time(?: bias)?",
    "Overfitting": r"over-?fit(?:ting|ted)?",
    "Cross-validation": r"cross-validat(?:ion|ed)",
    "Data leakage": r"leakage",
    "AUC": r"(?-i:AUC)",
    "Library size": r"library sizes?",
    "Size factor": r"size factors?",
    "UMI": r"(?-i:UMIs?)",
    "Single-cell data": r"(?-i:scRNA-seq)",
    "Pseudobulk": r"pseudo-?bulk",
    "CpG": r"(?-i:CpGs?)",
    "Beta value and M-value": r"beta[- ]values?|M-values?",
    "SNP": r"(?-i:SNPs?)",
    "Allele": r"alleles?",
    "Genotype": r"genotypes?",
    "Minor allele frequency": r"minor allele frequenc(?:y|ies)|(?-i:MAF)",
    "Linkage disequilibrium": r"linkage disequilibrium|(?-i:LD)",
    "GWAS": r"(?-i:GWAS)",
    "Population structure": r"population structure|population stratification",
    "Gene set and enrichment": r"gene sets?|enrichment",
    "Pseudotime": r"pseudotime",
    "Deconvolution": r"deconvolution",
    "Prior and posterior": r"posterior distributions?|posteriors?|prior distributions?|priors",
    "Credible interval": r"credible intervals?",
    "Bayes factor": r"Bayes factors?",
    "Markov chain Monte Carlo (MCMC)": r"Markov chain Monte Carlo|(?-i:MCMC)",
    "Monte Carlo simulation": r"Monte Carlo(?! standard)|simulation stud(?:y|ies)",
    "Prediction interval": r"prediction intervals?",
    "Parametric and nonparametric methods": r"non-?parametric",
    "Wald and likelihood ratio tests": r"Wald tests?|likelihood[- ]ratio tests?",
    "Weighted BH and independent filtering": r"independent filtering|weighted (?:BH|Benjamini-Hochberg)|(?-i:IHW)",
    "E-value (multiple testing)": r"(?-i:e-values?)",
    "Knockoff filter": r"knockoffs?(?: filter)?",
    "Deviance": r"deviances?",
    "Heteroscedasticity": r"heteroscedastic(?:ity)?",
    "Leverage and Cook's distance": r"leverages?|Cook's distances?",
    "Variance inflation factor": r"variance inflation factors?|(?-i:VIF)",
    "Spline": r"splines?",
    "Lasso and ridge regression": r"lasso|ridge regression|elastic net|penali[sz]ed regression",
    "Fixed and random effects": r"random effects?|fixed effects?|random intercepts?",
    "Reliability ratio and attenuation": r"reliability ratio|attenuation|attenuated",
    "Regression to the mean": r"regression to the mean",
    "Randomised quantile residual": r"(?:randomi[sz]ed )?quantile residuals?",
    "Meta-analysis": r"meta-analys[ie]s",
    "Eigenvalue and singular value": r"eigenvalues?|singular value decomposition|singular values?|(?-i:SVD)",
    "Precision matrix and partial correlation": r"precision matri(?:x|ces)|partial correlations?",
    "k-means and silhouette": r"k-means|silhouettes?",
    "Batch integration": r"batch integration|(?-i:MNN)|mutual nearest neighbours?",
    "Centred log-ratio": r"centred log-ratios?|(?-i:clr)",
    "PERMANOVA": r"(?-i:PERMANOVA)",
    "Moran's I": r"Moran's (?-i:I)",
    "Log-rank test": r"log-rank(?: tests?)?",
    "Competing risks": r"competing risks?",
    "Instrumental variable and Mendelian randomisation": r"Mendelian randomi[sz]ation|instrumental variables?",
    "E-value (sensitivity analysis)": r"(?-i:E-values?)",
    "Calibration": r"calibration",
    "Sensitivity and specificity": r"sensitivity and specificity|specificity",
    "Conformal prediction": r"conformal(?: prediction)?",
    "TPM and CPM": r"(?-i:TPM|CPM|FPKM)|counts per million|transcripts per million",
    "Heritability": r"heritabilit(?:y|ies)",
    "Polygenic score": r"polygenic (?:risk )?scores?|(?-i:PGS)",
    "Fine-mapping and credible set": r"fine-mapping|credible sets?",
    "Colocalisation": r"colocali[sz]ation",
}

# linked once, in Part 0 only
GENERIC = {"Variable", "Unit", "Population", "Sample", "Parameter", "Statistic",
           "Continuous variable", "Discrete variable", "Count variable",
           "Binary variable", "Categorical variable", "Ordinal variable",
           "Outcome", "Predictor", "Mean", "Median", "Probability", "Event",
           "Distribution", "Estimate", "Model", "Coefficient", "Distance",
           "Donor", "Gene expression and read counts", "pi0"}

# spans never rewritten; the first three may cross lines, the rest may not
PROTECT = [re.compile(p, re.S) for p in (r"```.*?```", r"\$\$.*?\$\$", r"<!--.*?-->")] + [
    re.compile(p, re.M) for p in (
        r"(?<![\\$])\$[^$\n]+?\$", r"`[^`\n]+`", r"!?\[[^\]\n]*\]\([^)\n]*\)",
        r"\[\^[^\]\n]+\]", r"<[^>\n]+>", r"https?://\S+", r"^#{1,6} .*$",
        r"^\*\*(?:Module|Notebook):\*\*.*$", r"^\[\^.*$", r"^\*\*(?:Assumes|Next):?\*\*.*$",
        r"^- .*\[(?:doi|PubMed)\]\(.*$")]          # a paper in a Sources list


# phrases where a glossary word is used in a different sense; never linked
NEVER_LINK = re.compile("|".join(p.replace(" ", r"\s+") for p in [
    r"uniformly", r"uniform shrinkage", r"trimming M-values", r"error contrasts",
    r"within-cluster dispersion", r"differences in \*dispersion\*",
    r"residual population structure", r"their independence",
    r"That independence", r"\), independence \(no confounding",
    r"by which clustering", r"and clustering destroy", r"with clustering or",
    r"negligible clustering", r"residual structure", r"run a dispersion",
    r"\| Statistics \|", r"the power \(6", r"dispersion versus location",
    r"original units", r"40 units", r"per unit of", r"typical distance",
    r"squared\* distance", r"distances from", r"or model the grouping",
    r"dispersion trap", r"a dispersion test", r"6th power", r"average distances", r"per unit dose", r"per unit \$x",
    r"with a dispersion test", r"Clustering reduces", r"level of clustering",
]))


# terms used in a different sense in particular Topics / modules: never linked there
SKIP_IN = {
    "Colocalisation": ["Topic 27:", "27_"],
    "E-value (sensitivity analysis)": ["Topic 36:", "36_"],
    "Calibration": ["Topic 34:", "Topic 35:", "Topic 37:", "Topic 41:", "34_", "37_", "39_", "41_"],
    "Sensitivity and specificity": ["42_"],
    "Independence of observations": ["Topic 51:", "51_"],
}


def skipped(head, where):
    return any(where.startswith(w) for w in SKIP_IN.get(head, []))


def slug(heading):
    s = heading.strip().lower()
    s = re.sub(r"[^\w\s-]", "", s)
    return re.sub(r"\s", "-", s)


def glossary_terms():
    """(title, file stem, regex) for every term page, longest titles first."""
    terms = []
    for fn in sorted(os.listdir(TERMS)):
        if not fn.endswith(".md"):
            continue
        with open(os.path.join(TERMS, fn), encoding="utf-8") as f:
            h = f.readline().lstrip("# ").strip()
        if h.endswith("(code)"):
            continue
        pat = PATTERNS.get(h, re.escape(h.lower()) + r"s?")
        terms.append((h, fn[:-3], re.compile(r"(?<![\w-])(?:" + pat + r")(?![\w-])", re.I)))
    # longest patterns first so "selection bias" wins over "bias"
    terms.sort(key=lambda t: -len(t[0]))
    return terms


def protected_mask(chunk):
    mask = bytearray(len(chunk))
    for rx in PROTECT + [NEVER_LINK]:
        for m in rx.finditer(chunk):
            mask[m.start():m.end()] = b"\x01" * (m.end() - m.start())
    return mask


def link_section(chunk, terms, is_part0, prefix="../terms/"):
    """Return (new_chunk, [(term, matched_text), ...])."""
    added = []
    name = chunk[:chunk.index("\n")].lstrip("# ") if "\n" in chunk else ""
    for head, stem, rx in terms:
        if head in GENERIC and not is_part0:
            continue
        if skipped(head, name):
            continue
        if f"{prefix}{stem}.md)" in chunk:
            continue
        mask = protected_mask(chunk)
        for m in rx.finditer(chunk):
            if any(mask[m.start():m.end()]):
                continue
            chunk = chunk[:m.start()] + f"[{m.group(0)}]({prefix}{stem}.md)" + chunk[m.end():]
            added.append((head, m.group(0)))
            break
    return chunk, added


def pages_main(check, listing):
    terms = glossary_terms()
    total = 0
    for fn in sorted(os.listdir(TOPICS)):
        path = os.path.join(TOPICS, fn)
        text = open(path, encoding="utf-8").read()
        new, added = link_section(text, terms, text.startswith("# 0."))
        total += len(added)
        if listing:
            for head, word in added:
                print(f"{fn[:40]:40s}  {word!r:32s} -> {head}")
        if added and not check and not listing:
            open(path, "w", encoding="utf-8").write(new)
    if check and total:
        print(f"topic pages: {total} terms not linked; run python3 tools/link_glossary.py")
        sys.exit(1)
    print(f"topic pages: {total} term links {'missing' if check else 'added'}")


def link_module(path, terms):
    """Link first uses of glossary terms in one module's markdown lines."""
    lines = open(path).read().split("\n")
    is_py = path.endswith(".py")
    in_md, idx = False, []
    for i, l in enumerate(lines):
        if is_py:
            if l.startswith("# %%"):
                in_md = "[markdown]" in l
                continue
            if in_md and (l == "#" or l.startswith("# ")):
                idx.append(i)
        elif l == "#'" or l.startswith("#' "):
            idx.append(i)
    pre = 2 if is_py else 3
    body = [lines[i][pre:] for i in idx]
    chunk = "\n".join(body)
    foundations = "/foundations/" in path
    added = []
    for head, anchor, rx in terms:
        if head in GENERIC and not foundations:
            continue
        if skipped(head, os.path.basename(path)):
            continue
        if head == "Distance" and not os.path.basename(path).startswith("18_"):
            continue                       # elsewhere "distance" is the everyday word
        if f"../../../docs/terms/{anchor}.md)" in chunk:
            continue
        mask = protected_mask(chunk)
        for m in rx.finditer(chunk):
            if any(mask[m.start():m.end()]):
                continue
            chunk = chunk[:m.start()] + f"[{m.group(0)}](../../../docs/terms/{anchor}.md)" + chunk[m.end():]
            added.append((head, m.group(0)))
            break
    new = chunk.split("\n")
    assert len(new) == len(idx)
    for i, t in zip(idx, new):
        lines[i] = lines[i][:pre] + t
    return "\n".join(lines), added


def modules_main(check):
    import glob
    terms = glossary_terms()
    total = 0
    for path in sorted(glob.glob(os.path.join(ROOT, "statsPy", "*", "*.py")) +
                       glob.glob(os.path.join(ROOT, "statsR", "*", "*.R"))):
        if ("/renv/" in path or "/biostat/" in path
                or os.path.basename(path).startswith(("course", "_"))):
            continue
        new, added = link_module(path, terms)
        total += len(added)
        if added and not check:
            open(path, "w").write(new)
        if added and "--list" in sys.argv:
            for head, word in added:
                print(f"{os.path.basename(path)[:40]:40s}  {word!r:32s} -> {head}")
    if check and total:
        print(f"modules: {total} glossary terms not linked; run python3 tools/link_glossary.py --modules")
        sys.exit(1)
    print(f"modules: {total} glossary links {'missing' if check else 'added'}")


def main():
    if "--modules" in sys.argv:
        return modules_main("--check" in sys.argv)
    return pages_main("--check" in sys.argv, "--list" in sys.argv)


if __name__ == "__main__":
    main()
