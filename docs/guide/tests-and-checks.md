# Tests and checks

```bash
bash tools/run_python_tests.sh            # run every Python module
bash tools/run_r_tests.sh                 # run every R module
bash tools/run_python_tests.sh core       # only one folder
python3 tools/check_docs.py               # fast documentation checks (no Docker)
```

The runners report PASS or FAIL per module and keep each module's output in
`/tmp/<module>.log`. `check_docs.py` checks that Python compiles, that links
resolve, that module numbers match topics, that every equation is explained,
and that the generated tables, glossary links, reading-order lines and the
README lists are up to date. When it says something is stale, run the tool
it names:

```bash
python3 tools/build_crossref.py           # reading order, tables, README lists, page links
python3 tools/link_glossary.py            # term links in the topic pages
python3 tools/link_glossary.py --modules  # term links in the modules
python3 tools/build_site.py --check       # the site's home page can be built
```
