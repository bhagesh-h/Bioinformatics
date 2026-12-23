# What is in the course

<!-- BEGIN crossref:facts -->
| What | Count |
|---|---|
| foundation notebooks | 7 |
| core modules | 37 |
| applied (bioinformatics) modules | 23 |
| case studies | 5 |
| notebooks in each language | 72 |
| topic pages (Part 0, Topics 1-59, appendices) | 74 |
| numbered equations | 505 |
| term pages | 248 |
| course library files per language | 30 |
<!-- END crossref:facts -->

| Path | What it is |
|---|---|
| `statsPy/`, `statsR/` | The course: each module as a plain script (`foundations/`, `core/`, `bioinformatics/`, `case_studies/`), the course library (`biostat/`), the shared helpers (`course.py`, `course.R`) and the executed notebooks (`notebooks/`) |
| `docs/topics/` | One page per topic: the question, the key equations with every symbol defined, the assumptions and the decision rules |
| `docs/terms/` | One page per term: in words, a formula, an example and where it is used |
| `docs/guide/` | These pages: how to start, study, run and rebuild the course |
| `docs/figures/` | The figures used by the topic and term pages |
| `data/real/` | Small real datasets used by case studies C2 and C5 |
| `docker/`, `env/` | The software images and their package lists |
| `tools/` | Test runners and the generators for notebooks, the library, the web site and tables |

Each module exists twice, once in Python and once in R, with the same
sections, the same story and the same figures. The scripts are the source;
the notebooks are generated from them and already run, so every result and
figure is there to read. A module's number is its topic number: notebook 13
goes with [Topic 13](../topics/topic-13-generalised-linear-models.md). The
full list is in the [module map](module-map.md).
