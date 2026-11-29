#!/usr/bin/env bash
# Build every notebook (both languages, executed) and then the web pages in
# html/, with an index at html/index.html. Runs inside Docker; takes a while.
#
#   bash tools/make_html.sh
set -euo pipefail
cd "$(dirname "$0")/.."
bash tools/build_notebooks.sh
python3 tools/build_html.py
echo "Open html/index.html in your browser."
