# The course library

Functions that later modules reuse are written once, in the module that
explains them, in a cell that starts with

```text
# Saved in the course library as biostat/<file>.py     (or .R)
```

`tools/build_library.py` copies those cells into `statsPy/biostat/` and
`statsR/biostat/`, so a later module can call `models.LinearModel(...)` or
`testing$bh_adjust(...)`. R library code names every package (`stats::sd`);
`tools/check_library.R` checks that.

```bash
python3 tools/build_library.py            # rebuild the library files
python3 tools/build_library.py --check    # are they up to date?
```
