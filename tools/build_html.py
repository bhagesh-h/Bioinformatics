#!/usr/bin/env python3
"""Build the course web site in html/: the same site CI publishes.

    html/index.html                   the course map (design in docs/_template.html)
    html/python/<track>/<module>.html every Python notebook, already run
    html/r/<track>/<module>.html      every R notebook, already run
    html/python/index.html, html/r/index.html   lists of the notebooks
    html/contents.html                the README: every topic, term and guide page by title
    html/topics/, html/terms/, html/guide/   every page under docs/, as a web page
    html/figures/, html/logo/         images used by the pages

Every page opens in any browser and needs nothing installed. Links between
pages are rewritten to point at the other pages of the site; links to files
that are not pages (a script, the licence) point at the file on GitHub.

The Python pages come from the committed .ipynb notebooks, converted with
`jupyter nbconvert --to html` in the course Python image. The R pages are the
.nb.html files made by tools/build_notebooks.sh (they are not committed, so
run that first). The reading pages are made by pandoc in the course R image.
Everything runs in Docker as your own user.

    python3 tools/build_html.py            # the whole site
    python3 tools/build_html.py python     # only the Python pages (plus the rest)
    python3 tools/build_html.py r          # only the R pages (plus the rest)
"""
import html
import os
import pathlib
import posixpath
import re
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_site  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "html"
REPO_URL = "https://github.com/bhagesh-h/Bioinformatics/blob/main/"
TRACKS = [("foundations", "Foundations: statistics from scratch"),
          ("core", "Core statistics"),
          ("bioinformatics", "Applied bioinformatics"),
          ("case_studies", "Case studies")]
PY_IMAGE = "learn-stats-py:1.0"
R_IMAGE = "learn-stats-r:1.0"
AS_ME = ["--user", f"{os.getuid()}:{os.getgid()}", "-e", "HOME=/tmp"]

# The reading pages: the README and every page under docs/<folder>/.
PAGE_FOLDERS = ("topics", "terms", "guide")


def reading_pages():
    """(markdown file in the repository, page on the site) for every reading page."""
    out = [("README.md", "contents.html")]
    for folder in PAGE_FOLDERS:
        for md in sorted((ROOT / "docs" / folder).glob("*.md")):
            out.append((f"docs/{folder}/{md.name}", f"{folder}/{md.stem}.html"))
    return out


# ---------------------------------------------------------------- links
def site_path(repo_path):
    """Where a repository file lives on the site, or None if it is not a page."""
    p = repo_path
    m = re.match(r"statsPy/notebooks/(\w+)/(.+)\.ipynb$", p)
    if m:
        return f"python/{m.group(1)}/{m.group(2)}.html"
    m = re.match(r"statsR/notebooks/(\w+)/(.+)\.(nb\.html|Rmd)$", p)
    if m:
        return f"r/{m.group(1)}/{m.group(2)}.html"
    if p == "README.md":
        return "contents.html"
    if p == "docs/index.html":
        return "index.html"
    m = re.match(r"docs/(topics|terms|guide)/(.+)\.md$", p)
    if m:
        return f"{m.group(1)}/{m.group(2)}.html"
    for prefix in ("docs/figures/", "docs/logo/"):
        if p.startswith(prefix):
            return p[len("docs/"):]
    return None


def rewrite_links(text, source, page):
    """Point every relative href/src in `text` at the right place on the site.

    source: the file's path in the repository (links are relative to it).
    page:   the page's path on the site (new links are made relative to it).
    """
    src_dir = posixpath.dirname(source)
    page_dir = posixpath.dirname(page)

    def fix(m):
        attr, target = m.group(1), m.group(2)
        # skip absolute links, anchors, and pieces of JavaScript ('...'+x+'...')
        if not target or re.match(r"^([a-z]+:|#|//|data:)", target) or re.search(r"['+${}]", target):
            return m.group(0)
        path, _, anchor = target.partition("#")
        repo = posixpath.normpath(posixpath.join(src_dir, path))
        if repo.startswith(".."):
            return m.group(0)
        dest = site_path(repo)
        if dest is None:
            new = REPO_URL + repo
        else:
            new = posixpath.relpath(dest, page_dir or ".")
        if anchor:
            new += "#" + anchor
        return f'{attr}="{new}"'

    return re.sub(r'\b(href|src)="([^"]*)"', fix, text)


# ---------------------------------------------------------------- page chrome
FONTS = ('<link rel="preconnect" href="https://fonts.googleapis.com">\n'
         '<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>\n'
         '<link href="https://fonts.googleapis.com/css2?family=Courier+Prime:ital,wght@0,400;0,700;1,400'
         '&family=Special+Elite&display=swap" rel="stylesheet">')

# The bar on top of every notebook page: back to the map, the same notebook in
# the other language, and the reading material. Same look as the course map.
BAR_CSS = """<style>
.course-bar{font-family:'Courier Prime','Courier New',monospace; font-size:14px;
  background:#fcfcf9; color:#141414; border-bottom:2px solid #141414;
  padding:10px 16px; display:flex; flex-wrap:wrap; gap:6px 18px; align-items:center;
  position:relative; z-index:10}
.course-bar a{color:#141414; text-decoration:none; border-bottom:1px solid transparent}
.course-bar a:hover{border-bottom-color:#141414}
.course-bar .home{font-family:'Special Elite','Courier Prime',monospace; font-size:16px}
.course-bar .here{background:#141414; color:#fcfcf9; padding:1px 6px}
</style>"""


def bar(page, other_lang_page, lang, maths=""):
    """Links for the bar on a notebook page (all relative to `page`)."""
    rel = lambda p: posixpath.relpath(p, posixpath.dirname(page))
    py = '<span class="here">Python</span>' if lang == "python" else \
        f'<a href="{rel(other_lang_page)}">Python</a>'
    r = '<span class="here">R</span>' if lang == "r" else \
        f'<a href="{rel(other_lang_page)}">R</a>'
    return (f'<nav class="course-bar" aria-label="Course">'
            f'<a class="home" href="{rel("index.html")}">Statistics for Bioinformatics</a>'
            
            f'<span>{py} / {r}</span>'
            + (f'<a href="{rel("topics/" + maths + ".html")}">The maths</a>' if maths else "")
            + f'<a href="{rel("contents.html")}">All topics and terms</a></nav>')


MATHS = {n["id"]: n["math"] for n in build_site.collect()["nodes"]}


def add_bar(text, page, other, lang):
    text = text.replace("</head>", FONTS + "\n" + BAR_CSS + "\n</head>", 1)
    maths = MATHS.get(posixpath.basename(page)[:-len(".html")], "")
    return re.sub(r"(<body[^>]*>)", lambda m: m.group(1) + bar(page, other, lang, maths), text, count=1)


# A plain page (reading material, notebook lists) in the course map's design.
PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} | Statistics for Bioinformatics</title>
<link rel="icon" type="image/png" href="{base}logo/favicon.png">
{fonts}
{mathjax}
<style>
:root{{--paper:#fcfcf9; --ink:#141414; --ink2:#3c3c3a; --grey:#7c7c78; --hair:rgba(20,20,20,.28);
  color-scheme:light}}
*{{box-sizing:border-box}}
html,body{{margin:0;padding:0}}
body{{color:var(--ink); background:var(--paper);
  font-family:'Courier Prime','Courier New',ui-monospace,monospace; line-height:1.6}}
.wrap{{max-width:900px; margin:0 auto; padding:0 16px}}
header{{display:flex; flex-wrap:wrap; align-items:center; gap:10px 22px; padding:22px 0 14px;
  border-bottom:2px solid var(--ink)}}
header .home{{display:flex; align-items:center; gap:12px; color:var(--ink); text-decoration:none;
  font-family:'Special Elite','Courier Prime',monospace; font-size:22px; line-height:1.1}}
header img{{width:46px; height:auto; transform:rotate(-2.2deg); mix-blend-mode:multiply}}
header nav{{display:flex; flex-wrap:wrap; gap:4px 16px; font-size:14px}}
header nav a{{color:var(--ink); text-decoration:none; border-bottom:1px solid transparent}}
header nav a:hover, header nav a[aria-current]{{border-bottom-color:var(--ink)}}
main{{padding:10px 0 60px; overflow-wrap:break-word}}
h1{{font-family:'Special Elite','Courier Prime',monospace; font-weight:400; font-size:34px;
  line-height:1.1; margin:26px 0 12px}}
h2{{font-size:21px; margin:38px 0 10px; padding-bottom:4px; border-bottom:1.5px solid var(--ink)}}
h3{{font-size:17px; margin:28px 0 8px}}
h4{{font-size:15px; margin:22px 0 6px}}
a{{color:var(--ink)}}
code{{font-family:inherit; background:rgba(0,0,0,.07); padding:0 4px}}
pre{{background:#fff; border:1px solid var(--hair); padding:10px 12px; overflow-x:auto}}
pre code{{background:none; padding:0}}
blockquote{{margin:14px 0; padding:2px 16px; border-left:3px solid var(--ink); color:var(--ink2)}}
img{{max-width:100%; height:auto; background:#fff}}
.table-wrap{{overflow-x:auto}}
table{{border-collapse:collapse; margin:14px 0; font-size:14px}}
th,td{{border-bottom:1px solid var(--hair); padding:5px 10px 5px 0; text-align:left; vertical-align:top}}
th{{border-bottom:1.5px solid var(--ink)}}
mjx-container[display="true"]{{overflow-x:auto; overflow-y:hidden}}
ol.nbs{{list-style:none; margin:0; padding:0}}
ol.nbs li{{display:flex; gap:14px; padding:7px 0; border-bottom:1px solid var(--hair)}}
ol.nbs .key{{min-width:2.8em; font-weight:700}}
ol.nbs a{{text-decoration:none}}
ol.nbs a:hover{{text-decoration:underline; text-underline-offset:3px}}
footer{{border-top:2px solid var(--ink); padding:16px 0 50px; font-size:13.5px; color:var(--ink2)}}
</style>
</head>
<body>
<div class="wrap">
<header>
  <a class="home" href="{base}index.html"><img src="{base}logo/logo-photocopy.png" alt="">Statistics for Bioinformatics</a>
  <nav aria-label="Course">{nav}</nav>
</header>
<main>
{body}
</main>
<footer>Released under the GNU General Public License v3.0.
  <a href="https://github.com/bhagesh-h/Bioinformatics/">Source on GitHub</a></footer>
</div>
</body>
</html>
"""

MATHJAX = """<script>window.MathJax={tex:{inlineMath:[['$','$'],['\\\\(','\\\\)']],
displayMath:[['$$','$$'],['\\\\[','\\\\]']]}};</script>
<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-chtml.js"></script>"""


def plain_page(page, title, body, math=False):
    base = posixpath.relpath(".", posixpath.dirname(page) or ".") + "/"
    base = "" if base == "./" else base
    items = [("index.html", "Home"), ("contents.html", "All topics and terms"),
             ("python/index.html", "Python notebooks"), ("r/index.html", "R notebooks"),
             ("guide/how-to-study.html", "How to study")]
    nav = " ".join(f'<a href="{base}{href}"' + (' aria-current="page"' if href == page else "")
                   + f">{name}</a>" for href, name in items)
    out = OUT / page
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(PAGE.format(title=html.escape(title), base=base, fonts=FONTS,
                               mathjax=MATHJAX if math else "", nav=nav, body=body),
                   encoding="utf-8")


# ---------------------------------------------------------------- notebooks
def sort_key(path):
    """Course order: F1..F7, 00..57 (28a before 28b), C1..C5."""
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


def docker(image, command):
    subprocess.run(["docker", "run", "--rm", *AS_ME, "-v", f"{ROOT}:/work", "-w", "/work",
                    image, "bash", "-c", command], check=True)


def build_python():
    source = ROOT / "statsPy" / "notebooks"
    commands = []
    for track, _ in TRACKS:
        notebooks = sorted((source / track).glob("*.ipynb"), key=sort_key)
        if notebooks:
            (OUT / "python" / track).mkdir(parents=True, exist_ok=True)
            files = " ".join(f"'{nb.relative_to(ROOT)}'" for nb in notebooks)
            commands.append(f"jupyter nbconvert --to html --log-level ERROR "
                            f"--output-dir 'html/python/{track}' {files}")
    docker(PY_IMAGE, " && ".join(commands))
    pages = []
    for track, _ in TRACKS:
        for nb in sorted((source / track).glob("*.ipynb"), key=sort_key):
            page = f"python/{track}/{nb.stem}.html"
            text = (OUT / page).read_text(encoding="utf-8")
            text = rewrite_links(text, str(nb.relative_to(ROOT)), page)
            text = add_bar(text, page, f"r/{track}/{nb.stem}.html", "python")
            (OUT / page).write_text(text, encoding="utf-8")
            pages.append((track, nb.stem))
    return pages


def build_r():
    source = ROOT / "statsR" / "notebooks"
    pages = []
    for track, _ in TRACKS:
        for nb in sorted((source / track).glob("*.nb.html"), key=sort_key):
            stem = nb.name[:-len(".nb.html")]
            page = f"r/{track}/{stem}.html"
            text = rewrite_links(nb.read_text(encoding="utf-8"), str(nb.relative_to(ROOT)), page)
            text = add_bar(text, page, f"python/{track}/{stem}.html", "r")
            (OUT / page).parent.mkdir(parents=True, exist_ok=True)
            (OUT / page).write_text(text, encoding="utf-8")
            pages.append((track, stem))
    if not pages:
        print("R: no .nb.html notebooks found; run  bash tools/build_notebooks.sh r  first")
    return pages


def write_list(lang, pages):
    scripts, ext = (ROOT / "statsPy", ".py") if lang == "python" else (ROOT / "statsR", ".R")
    name = "Python" if lang == "python" else "R"
    sections = []
    for track, heading in TRACKS:
        rows = []
        for t, stem in pages:
            if t != track:
                continue
            full = module_title(scripts / track / (stem + ext))
            short = re.sub(r"^(Foundations|Module|Applied|Case study)\s+\w+:\s*", "", full)
            rows.append(f'<li><span class="key">{html.escape(stem.split("_")[0])}</span>'
                        f'<a href="{track}/{stem}.html">{html.escape(short)}</a></li>')
        if rows:
            sections.append(f"<h2>{html.escape(heading)}</h2>\n<ol class=\"nbs\">\n"
                            + "\n".join(rows) + "\n</ol>")
    body = (f"<h1>{name} notebooks</h1>\n<p>Every notebook of the course in {name}, already run: "
            f"the full text, code, tables and figures. {len(pages)} notebooks, listed by track. "
            f'The <a href="../index.html">course map</a> gives the reading order.</p>\n'
            + "\n".join(sections))
    plain_page(f"{lang}/index.html", f"{name} notebooks", body)


# ---------------------------------------------------------------- reading
def build_reading():
    """Render the README and every docs/ page with pandoc, in the R image."""
    tmp = OUT / ".pandoc"
    tmp.mkdir(parents=True, exist_ok=True)
    pages = reading_pages()
    listing = tmp / "list.txt"
    listing.write_text("".join(f"{md}\thtml/.pandoc/{i}.html\n" for i, (md, _) in enumerate(pages)))
    docker(R_IMAGE, "while IFS=$'\\t' read -r md out; do pandoc -f gfm+tex_math_dollars+footnotes "
                    "-t html --mathjax --wrap=none -o \"$out\" \"$md\"; done < html/.pandoc/list.txt")
    for i, (md, page) in enumerate(pages):
        body = (tmp / f"{i}.html").read_text(encoding="utf-8")
        body = rewrite_links(body, md, page)
        body = re.sub(r"<table>", '<div class="table-wrap"><table>', body)
        body = body.replace("</table>", "</table></div>")
        title = (ROOT / md).read_text(encoding="utf-8").split("\n", 1)[0].lstrip("# ").strip()
        if md == "README.md":
            title = "All topics and terms"
            body = re.sub(r'<h1[^>]*>.*?</h1>', "<h1>All topics and terms</h1>", body, count=1, flags=re.S)
        plain_page(page, re.sub(r"<[^>]+>", "", title), body, math=True)
    shutil.rmtree(tmp)
    return len(pages)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    OUT.mkdir(exist_ok=True)
    if which in ("all", "python"):
        shutil.rmtree(OUT / "python", ignore_errors=True)
        pages = build_python()
        write_list("python", pages)
        print(f"Python: {len(pages)} pages")
    if which in ("all", "r"):
        shutil.rmtree(OUT / "r", ignore_errors=True)
        pages = build_r()
        write_list("r", pages)
        print(f"R: {len(pages)} pages")
    print(f"reading: {build_reading()} pages")
    for folder in ("figures", "logo"):
        shutil.rmtree(OUT / folder, ignore_errors=True)
        shutil.copytree(ROOT / "docs" / folder, OUT / folder)
    build_site.write(str(OUT / "index.html"))
    (OUT / ".nojekyll").write_text("")
    print("Open html/index.html in your browser.")


if __name__ == "__main__":
    main()
