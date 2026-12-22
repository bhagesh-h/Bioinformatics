# Starting the notebooks

```bash
bash start.sh          # Python notebooks, in JupyterLab
bash start.sh r        # R notebooks, in RStudio
bash start.sh stop     # stop them (Ctrl+C in the start window does the same)
```

`start.sh` checks that Docker is running, builds the image the first time
(`learn-stats-py:1.0`, or `learn-stats-r:1.0` plus a thin RStudio layer),
starts the server with this folder mounted so your work is saved here, picks
a free port (from 8888 or 8787), and opens your browser.

Both servers listen on `127.0.0.1` only, so no other computer can reach them.
`NO_BROWSER=1 bash start.sh` prints the address instead of opening a browser
(useful over SSH with `ssh -L 8888:127.0.0.1:8888`). On Windows, run it from
the Ubuntu (WSL) terminal that Docker Desktop uses.

Without the script:

```bash
docker run --rm -p 127.0.0.1:8888:8888 --user "$(id -u):$(id -g)" \
    -e HOME=/tmp -e MPLCONFIGDIR=/tmp -v "$PWD":/work -w /work \
    learn-stats-py:1.0 jupyter lab --ip=0.0.0.0 --no-browser
```

To read without running anything, use the web site,
<https://bhagesh-h.github.io/Bioinformatics/>: every notebook in both
languages, already run, plus these pages.
