# Package and import (code)

**In words.** A *package* (or *library*) is a collection of ready-made
functions. You load it once at the top of a script.

**In code.**

| Python | R |
|---|---|
| `import numpy as np` (arrays and maths; `np` is a short nickname) | base R has vectors built in |
| `import scipy.stats as st` (distributions and tests) | `library(stats)` (loaded automatically) |
| `import matplotlib.pyplot as plt` (plots) | base graphics are built in |
| `import pandas as pd` (tables) | data frames are built in |
| `import statsmodels.formula.api as smf` (models) | `lm()`, `glm()` are built in |
