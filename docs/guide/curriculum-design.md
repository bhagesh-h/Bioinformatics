# How the curriculum is designed

The course teaches **statistical decisions**, not function calls. The
question throughout is: what decision is being made, under which
assumptions, for which biological unit and data type?

This curriculum is designed for learning **statistical decision-making through R-based bioinformatics analyses**, without prescribing scripts. The goal is to learn how to move from a biological question and experimental design to an appropriate data representation, statistical model, diagnostic strategy, uncertainty statement, and reproducible conclusion.

The curriculum is current to September 2026. The current Bioconductor release is 3.23, designed for R 4.6, and includes 2,418 software packages, 437 experiment-data packages, 928 annotation packages, 28 workflows, and eight books. Core Bioconductor data structures remain central: `SummarizedExperiment` coordinates matrix-like assays with feature and sample metadata, while `MultiAssayExperiment` coordinates multiple assays measured on overlapping sets of biological units.[^1][^2][^3]

## The order of learning

1. Learn the unit of analysis and the process that made the data.
2. Learn estimation, uncertainty, tests and multiplicity.
3. Learn linear models as the framework that joins them.
4. Extend models to counts, proportions, repeated measures, survival and
   high-dimensional data.
5. Apply these ideas to each kind of bioinformatics data.
6. Finish with prediction, causal reasoning, multi-omics, sensitivity
   analysis and reproducibility.

The exact order of the notebooks is in [the reading order](reading-order.md).

## How every module is built

Every module performs the naive analysis first, measures how wrong it is
against a simulated truth, then does it correctly and measures that too.
Most end by running the whole pipeline on data with no signal, because a
method that cannot return "nothing" on noise is not usable. Each topic page
states the decision the topic supports under "Why this topic matters".

## Priorities from the recent literature

- **Biological replication before cell count:** Single-cell differential analyses should preserve donor-level replication. Pseudobulk or subject-aware mixed models remain better-supported defaults than naive per-cell tests.[^27][^24][^25][^22]
- **Effect sizes before dichotomies:** Interpret exact p-values with effect estimates, uncertainty intervals, design assumptions, and biological relevance rather than relying on a universal 0.05 boundary.[^7][^8][^6][^9]
- **Batch prevention before correction:** Randomization, balanced processing, common references, and pre/post-correction diagnostics remain more defensible than attempting to recover biology from completely confounded batches.[^47][^18]
- **Assay-aware likelihoods:** Raw RNA-seq counts belong in count-aware methods such as DESeq2 or edgeR; transformed values may be used in methods such as voom when the mean-variance relationship is explicitly modelled.[^19][^21][^22]
- **Compositional awareness:** Microbiome and cell-composition measurements require methods that respect sampling fractions, taxon-specific biases, totals, and compositional constraints.[^40][^38]
- **Replicated spatial inference:** Spatial maps alone do not provide patient-level replication. Newer spatial methods increasingly focus on comparing spatial functions or patterns across replicated samples and nested designs.[^41]
- **Reproducible containers and environments:** `SummarizedExperiment` and `MultiAssayExperiment` remain foundational for keeping measurements aligned with metadata, while Bioconductor 3.23 targets R 4.6.[^3][^1][^2]

## Sources

[^1]: [Bioconductor 3.23 Released](https://www.bioconductor.org/news/bioc_3_23_release/) - Bioconductor 3.23, consisting of 2418 software packages, 437 experiment data packages, 928 annotatio...
[^2]: [SummarizedExperiment](https://bioconductor.org/packages/release/bioc/html/SummarizedExperiment.html) - The SummarizedExperiment container contains one or more assays, each represented by a matrix-like ob...
[^3]: [MultiAssayExperiment](https://www.bioconductor.org/packages/devel/bioc/manuals/MultiAssayExperiment/man/MultiAssayExperiment.pdf)
[^6]: [The ASA Statement on p-Values: Context, Process, and Purpose](https://www.tandfonline.com/doi/full/10.1080/00031305.2016.1154108) - Published in The American Statistician (Vol. 70, No. 2, 2016)
[^7]: [ASA President's Task Force Statement on Statistical Significance ...](https://magazine.amstat.org/blog/2021/08/01/task-force-statement-p-value/)
[^8]: [Moving to a World Beyond "p < 0.05" - Taylor & Francis](https://www.tandfonline.com/doi/full/10.1080/00031305.2019.1583913) - Published in The American Statistician (Vol. 73, No. sup1, 2019)
[^9]: [Exploring the proper use of p-values and confidence intervals ...](https://pmc.ncbi.nlm.nih.gov/articles/PMC12834938/) - Misinterpretation of null-hypothesis tests (p-values) and confidence intervals has been a longstandi...
[^18]: [Assessing and mitigating batch effects in large-scale omics studies - Genome Biology](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-024-03401-9) - Batch effects in omics data are notoriously common technical variations unrelated to study objective...
[^19]: [RNA-seq workflow: gene-level exploratory analysis and ...](https://www.bioconductor.org/packages//release/workflows/vignettes/rnaseqGene/inst/doc/rnaseqGene.html)
[^21]: [Analyzing RNA-seq data with DESeq2](https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
[^22]: [edgeR: differential analysis of sequence read count data User's Guide](https://bioconductor.org/packages//release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
[^24]: [Confronting false discoveries in single-cell differential expression](https://www.nature.com/articles/s41467-021-25960-2) - Differential expression analysis of single-cell transcriptomics allows scientists to dissect cell-ty...
[^25]: [Benchmarking methods for detecting differential states ... - PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC9487674/) - Single-cell RNA-sequencing (scRNA-seq) enables researchers to quantify transcriptomes of thousands o...
[^27]: [Single-cell differential expression analysis between conditions within nested settings](https://www.biorxiv.org/content/10.1101/2024.08.01.606200v1.full.pdf)
[^38]: [ANCOMBC.pdf](https://www.bioconductor.org/packages/devel/bioc/manuals/ANCOMBC/man/ANCOMBC.pdf)
[^40]: [ANCOM-BC Tutorial - Bioconductorwww.bioconductor.org > devel > bioc > vignettes > ANCOMBC > inst > doc](https://www.bioconductor.org/packages/devel/bioc/vignettes/ANCOMBC/inst/doc/ANCOMBC.html)
[^41]: [36 Differential colocalization - Orchestrating Spatial Transcriptomics ...](https://bioconductor.org/books/release/OSTA/pages/mult-diff-colocalization.html) - CRAWDAD (Dos Santos Peixoto et al. 2025) is an R package for multi-scale characterization of spatial...
[^47]: [Correcting batch effects in large-scale multiomics studies using a ...](https://link.springer.com/article/10.1186/s13059-023-03047-z?error=cookies_not_supported&code=aaada5e0-43fa-4722-9164-a8bf8be5a0e6)
