# Running a module as a script

Every module also runs top to bottom as a script and prints its results:

```bash
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
    -v "$PWD":/work -w /work/statsPy/core learn-stats-py:1.0 \
    python 13_generalized_linear_models.py

docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
    -v "$PWD":/work -w /work/statsR/core learn-stats-r:1.0 \
    Rscript 13_generalized_linear_models.R
```

Figures are saved under `results/python/<module>/` and `results/r/<module>/`
(set `STATS_OUT` to change this). The numbers quoted in the text match the
committed random seeds; change a seed and they change too.
