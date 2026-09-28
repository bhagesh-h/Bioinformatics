#!/usr/bin/env bash
# =============================================================================
# start.sh - open the course notebooks in your web browser, with one command.
#
#   bash start.sh          Python notebooks, in JupyterLab
#   bash start.sh r        R notebooks, in RStudio
#   bash start.sh stop     stop whichever one is running
#
# Everything runs inside Docker, so nothing is installed on your computer
# except Docker itself. The first run builds the software image, which takes
# a while (about 10 minutes for Python, 20 for R) and happens only once.
#
# The notebooks are only reachable from this computer (127.0.0.1). Work is
# saved into this folder, so it is still there next time.
# Written for bash 3.2 as well, so it runs unchanged on macOS.
# =============================================================================
set -euo pipefail

cd "$(dirname "$0")"
ROOT="$PWD"

PY_IMAGE=learn-stats-py:1.0
R_IMAGE=learn-stats-r:1.0
RSTUDIO_IMAGE=learn-stats-rstudio:1.0
PY_NAME=learn-jupyter
R_NAME=learn-rstudio
FIRST_NOTEBOOK=statsPy/notebooks/foundations/F1_variables_populations_samples.ipynb

say()  { printf '%s\n' "$*"; }
fail() { printf '\n%s\n\n' "$*" >&2; exit 1; }

usage() {
    say "Usage:"
    say "  bash start.sh          open the Python notebooks (JupyterLab)"
    say "  bash start.sh r        open the R notebooks (RStudio)"
    say "  bash start.sh stop     stop them"
}

# ---------------------------------------------------------------- checks
check_docker() {
    command -v docker >/dev/null 2>&1 || fail "Docker is not installed.
Install Docker Desktop from https://www.docker.com/products/docker-desktop/
(on Linux you can also install Docker Engine), open it, then run this again."
    local out
    if ! out=$(docker info 2>&1); then
        case "$out" in
            *"permission denied"*)
                fail "Docker is installed, but your user may not use it yet.
On Linux run:   sudo usermod -aG docker \$USER
then log out and back in, and run this again." ;;
            *)
                fail "Docker is installed but not running.
Start Docker Desktop (on Linux: sudo systemctl start docker), wait until it
says it is running, then run this again." ;;
        esac
    fi
}

# Build an image the first time it is needed.  $1 tag, $2 Dockerfile, $3 context, $4 minutes
ensure_image() {
    docker image inspect "$1" >/dev/null 2>&1 && return 0
    say ""
    say "First run: building the software image $1."
    say "This takes about $4 minutes and happens only once. Please wait..."
    say ""
    docker build -f "$2" -t "$1" "$3" || fail "Building $1 failed. Check your internet
connection and that Docker has enough disk space (about 4 GB), then run this again."
}

# First free port on this computer, starting at $1.
free_port() {
    local p=$1
    while (echo >"/dev/tcp/127.0.0.1/$p") >/dev/null 2>&1; do
        p=$((p + 1))
        [ "$p" -gt $(($1 + 50)) ] && fail "No free port found near $1."
    done
    echo "$p"
}

# Wait until $1 (a URL) answers, while the container $2 is still running.
wait_until_ready() {
    local i
    for i in $(seq 1 90); do
        docker ps -q --filter "name=^/$2\$" | grep -q . ||
            { docker logs "$2" 2>&1 | tail -20; fail "The notebook server stopped while starting (log above)."; }
        if command -v curl >/dev/null 2>&1; then
            curl -s -o /dev/null "$1" && return 0
        elif [ "$i" -ge 10 ]; then
            return 0
        fi
        sleep 1
    done
    fail "The notebook server did not start within 90 seconds.
See what went wrong with:  docker logs $2"
}

open_browser() {
    [ -n "${NO_BROWSER:-}" ] && return 0     # NO_BROWSER=1 bash start.sh: only print the address
    {
        if command -v wslview >/dev/null 2>&1; then wslview "$1"
        elif grep -qi microsoft /proc/version 2>/dev/null && command -v cmd.exe >/dev/null 2>&1; then cmd.exe /c start "" "$1"
        elif [ "$(uname)" = Darwin ]; then open "$1"
        elif command -v xdg-open >/dev/null 2>&1; then xdg-open "$1"
        fi
    } >/dev/null 2>&1 || true
}

# Stop an earlier session with the same name, if any.
remove_old() {
    if docker ps -aq --filter "name=^/$1\$" | grep -q .; then
        say "An earlier session was still running; restarting it."
        docker rm -f "$1" >/dev/null
    fi
}

# Keep this window attached; Ctrl+C (or closing the window) stops the server.
stay_attached() {
    local name=$1
    trap 'say ""; say "Stopping..."; docker stop -t 10 "$name" >/dev/null 2>&1 || true; say "Stopped. Run bash start.sh again to continue."; exit 0' INT TERM HUP
    docker wait "$name" >/dev/null 2>&1 &
    wait $! || true
    say "The notebook server has stopped."
}

banner() {  # $1 what, $2 url, $3 hint
    say ""
    say "=================================================================="
    say "  $1 are open in your web browser."
    say ""
    say "  If no page opened, copy this address into your browser:"
    say "    $2"
    say ""
    say "  $3"
    say "  Your work is saved in this folder."
    say "  Leave this window open while you work."
    say "  To stop: press Ctrl+C in this window."
    say "=================================================================="
}

# ---------------------------------------------------------------- Python
start_python() {
    check_docker
    ensure_image "$PY_IMAGE" docker/Dockerfile.python . 10
    remove_old "$PY_NAME"
    local port token url
    port=$(free_port 8888)
    token=$(head -c 16 /dev/urandom | od -An -tx1 | tr -d ' \n')
    say "Starting JupyterLab..."
    docker run -d --rm --name "$PY_NAME" \
        -p "127.0.0.1:$port:8888" \
        --user "$(id -u):$(id -g)" -e HOME=/tmp -e MPLCONFIGDIR=/tmp \
        -v "$ROOT":/work -w /work \
        "$PY_IMAGE" \
        jupyter lab --ip=0.0.0.0 --port=8888 --no-browser \
            --ServerApp.root_dir=/work --IdentityProvider.token="$token" >/dev/null
    wait_until_ready "http://127.0.0.1:$port/api/status?token=$token" "$PY_NAME"
    url="http://127.0.0.1:$port/lab/tree/$FIRST_NOTEBOOK?token=$token"
    open_browser "$url"
    banner "The Python notebooks" "$url" \
        "Run a cell with Shift+Enter. All notebooks are in statsPy/notebooks/."
    stay_attached "$PY_NAME"
}

# ---------------------------------------------------------------- R
start_r() {
    check_docker
    ensure_image "$R_IMAGE" docker/Dockerfile.r . 20
    ensure_image "$RSTUDIO_IMAGE" docker/Dockerfile.rstudio docker 5
    remove_old "$R_NAME"
    local port url
    port=$(free_port 8787)
    # On Linux, run RStudio as your own user id so files it saves belong to
    # you. Docker Desktop (macOS, Windows) maps ownership by itself.
    local ids=()
    if [ "$(uname)" = Linux ] && ! grep -qi microsoft /proc/version 2>/dev/null; then
        ids=(-e "USERID=$(id -u)" -e "GROUPID=$(id -g)")
    fi
    say "Starting RStudio..."
    docker run -d --rm --name "$R_NAME" \
        -p "127.0.0.1:$port:8787" \
        -e DISABLE_AUTH=true ${ids[@]+"${ids[@]}"} \
        -v "$ROOT":/home/rstudio/learn \
        "$RSTUDIO_IMAGE" >/dev/null
    url="http://127.0.0.1:$port"
    wait_until_ready "$url" "$R_NAME"
    open_browser "$url"
    banner "The R notebooks" "$url" \
        "In the Files pane, open a .Rmd file and press the green arrows to run it."
    stay_attached "$R_NAME"
}

# ---------------------------------------------------------------- main
case "${1:-python}" in
    python|py|jupyter) start_python ;;
    r|R|rstudio)       start_r ;;
    stop)
        docker rm -f "$PY_NAME" "$R_NAME" >/dev/null 2>&1 || true
        say "Stopped." ;;
    -h|--help|help)    usage ;;
    *)                 usage; exit 1 ;;
esac
