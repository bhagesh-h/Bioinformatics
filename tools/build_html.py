#!/usr/bin/env python3
"""Render every executed notebook as a stand-alone HTML page, with an index.

    statsPy/notebooks/<track>/<module>.ipynb    ->  html/python/<track>/<module>.html
    statsR/notebooks/<track>/<module>.nb.html   ->  html/r/<track>/<module>.html
    plus html/index.html, html/python/index.html and html/r/index.html

Each page opens in any browser, with every table and figure, and needs
nothing installed. Links between modules are rewritten to point at the other
HTML pages; links to stats.md and glossary.md still point at the course
folder (html/<language>/<track>/ sits at the same depth as
statsPy/notebooks/<track>/).

The Python pages are made by `jupyter nbconvert --to html` inside the course
Docker image, run as your own user. The R notebooks (.nb.html) are already
HTML, rendered by tools/build_notebooks.sh; they are copied and their links
rewritten. Run tools/build_notebooks.sh first so the notebooks are current.

    python3 tools/build_html.py            # both languages
    python3 tools/build_html.py python     # one language
    python3 tools/build_html.py r
"""
import html
import os
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
TRACKS = [("foundations", "Foundations: statistics from scratch"),
          ("core", "Core statistics"),
          ("bioinformatics", "Applied bioinformatics"),
          ("case_studies", "Case studies")]
PY_IMAGE = "learn-stats-py:1.0"


def sort_key(path):
    """Course order: F1..F6, 00..51 (28a before 28b), C1..C4."""
    stem = path.name.split("_")[0]
    m = re.match(r"([A-Z]?)(\d+)([a-z]?)", stem)
    return (m.group(1), int(m.group(2)), m.group(3)) if m else (stem, 0, "")


def module_title(script):
    """The first '# # ...' (Python) or "#' # ..." (R) heading of a module script."""
    if not script.exists():
        return script.stem
    for line in script.read_text(encoding="utf-8").splitlines():
        m = re.match(r"^#'?\s+#\s+(.+)$", line)
        if m:
            return m.group(1).strip()
    return script.stem


def rewrite_links(text, old_suffix):
    """Point links to other notebooks at their .html pages."""
    pattern = re.compile(r'(href=")([^"#:]+?)' + re.escape(old_suffix) + r'(["#])')
    return pattern.sub(lambda m: m.group(1) + m.group(2) + ".html" + m.group(3), text)


def build_python():
    source = ROOT / "statsPy" / "notebooks"
    target = ROOT / "html" / "python"
    commands = []
    for track, _ in TRACKS:
        notebooks = sorted((source / track).glob("*.ipynb"), key=sort_key)
        if not notebooks:
            continue
        (target / track).mkdir(parents=True, exist_ok=True)
        files = " ".join(f"'{nb.relative_to(ROOT)}'" for nb in notebooks)
        commands.append(f"jupyter nbconvert --to html --log-level ERROR "
                        f"--output-dir 'html/python/{track}' {files}")
    user = f"{os.getuid()}:{os.getgid()}"
    subprocess.run(["docker", "run", "--rm", "--user", user, "-e", "HOME=/tmp",
                    "-v", f"{ROOT}:/work", "-w", "/work", PY_IMAGE,
                    "bash", "-c", " && ".join(commands)], check=True)
    pages = []
    for track, _ in TRACKS:
        for page in sorted((target / track).glob("*.html"), key=sort_key):
            page.write_text(rewrite_links(page.read_text(encoding="utf-8"), ".ipynb"),
                            encoding="utf-8")
            pages.append((track, page))
    return pages


def build_r():
    source = ROOT / "statsR" / "notebooks"
    target = ROOT / "html" / "r"
    pages = []
    for track, _ in TRACKS:
        notebooks = sorted((source / track).glob("*.nb.html"), key=sort_key)
        if not notebooks:
            continue
        (target / track).mkdir(parents=True, exist_ok=True)
        for nb in notebooks:
            page = target / track / nb.name.replace(".nb.html", ".html")
            page.write_text(rewrite_links(nb.read_text(encoding="utf-8"), ".nb.html"),
                            encoding="utf-8")
            pages.append((track, page))
    return pages


INDEX = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<style>
:root {{ --bg: #fbfaf7; --fg: #1d1d1f; --muted: #5f5f66; --line: #dedbd2; --link: #1f5fa8; }}
@media (prefers-color-scheme: dark) {{
  :root {{ --bg: #17181b; --fg: #ececec; --muted: #a3a3aa; --line: #34353a; --link: #8ab4f8; }}
}}
body {{ background: var(--bg); color: var(--fg); margin: 0;
       font: 16px/1.55 -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif; }}
main {{ max-width: 860px; margin: 0 auto; padding: 32px 16px 64px; }}
h1 {{ font-size: 1.7rem; margin: 0 0 4px; }}
h2 {{ font-size: 1.15rem; margin: 32px 0 8px; border-bottom: 1px solid var(--line); padding-bottom: 4px; }}
p.lead {{ color: var(--muted); margin: 0 0 8px; }}
ol {{ margin: 0; padding-left: 0; list-style: none; }}
li {{ display: flex; gap: 12px; padding: 6px 0; border-bottom: 1px solid var(--line); }}
li span.key {{ min-width: 3.2em; color: var(--muted); font-variant-numeric: tabular-nums; }}
a {{ color: var(--link); text-decoration: none; }}
a:hover {{ text-decoration: underline; }}
nav {{ margin-top: 12px; font-size: 0.95rem; }}
</style>
</head>
<body>
<main>
<h1>{title}</h1>
<p class="lead">Every notebook of the course, already run, as a page you can read in any
browser. Each page holds the full text, code, tables and figures. {count} notebooks.</p>
<nav>{other}</nav>
{sections}
</main>
</body>
</html>
"""


def write_index(language, pages):
    if language == "python":
        folder, scripts, ext = ROOT / "html" / "python", ROOT / "statsPy", ".py"
        title = "Statistics for Bioinformatics: Python notebooks"
        other = ('<a href="../r/index.html">R notebooks</a> &middot; '
                 '<a href="../../docs/index.html">course map</a>')
    else:
        folder, scripts, ext = ROOT / "html" / "r", ROOT / "statsR", ".R"
        title = "Statistics for Bioinformatics: R notebooks"
        other = ('<a href="../python/index.html">Python notebooks</a> &middot; '
                 '<a href="../../docs/index.html">course map</a>')
    sections = []
    for track, heading in TRACKS:
        rows = []
        for page_track, page in pages:
            if page_track != track:
                continue
            stem = page.name[:-len(".html")]
            full_title = module_title(scripts / track / (stem + ext))
            short = re.sub(r"^(Foundations|Module|Applied|Case study)\s+\w+:\s*", "", full_title)
            key = stem.split("_")[0]
            rows.append(f'<li><span class="key">{html.escape(key)}</span>'
                        f'<a href="{track}/{html.escape(page.name)}">{html.escape(short)}</a></li>')
        if rows:
            sections.append(f"<h2>{html.escape(heading)}</h2>\n<ol>\n" + "\n".join(rows) + "\n</ol>")
    (folder / "index.html").write_text(
        INDEX.format(title=title, count=len(pages), other=other, sections="\n".join(sections)),
        encoding="utf-8")
    return folder / "index.html"


def write_top_index():
    """html/index.html: one page that points to both languages."""
    body = ('<h2>Choose a language</h2>\n<ol>\n'
            '<li><span class="key">Python</span><a href="python/index.html">Python notebooks</a></li>\n'
            '<li><span class="key">R</span><a href="r/index.html">R notebooks</a></li>\n</ol>')
    (ROOT / "html" / "index.html").write_text(
        INDEX.format(title="Statistics for Bioinformatics: notebooks as web pages", count="All",
                     other='<a href="../docs/index.html">course map</a>', sections=body), encoding="utf-8")


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which in ("all", "python"):
        shutil.rmtree(ROOT / "html" / "python", ignore_errors=True)
        pages = build_python()
        index = write_index("python", pages)
        print(f"Python: {len(pages)} pages, index {index.relative_to(ROOT)}")
    if which in ("all", "r"):
        shutil.rmtree(ROOT / "html" / "r", ignore_errors=True)
        pages = build_r()
        index = write_index("r", pages)
        print(f"R: {len(pages)} pages, index {index.relative_to(ROOT)}")
    write_top_index()
    print("index: html/index.html")


if __name__ == "__main__":
    main()
