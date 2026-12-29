#!/usr/bin/env python3
"""Build the course web site in html/: the same site CI publishes.

    html/index.html                   the course map (design in docs/_template.html)
    html/python/<track>/<module>.html every Python notebook, already run
    html/r/<track>/<module>.html      every R notebook, already run
    html/python/index.html, html/r/index.html   lists of the notebooks
    html/contents.html                the README: every topic, term and guide page by title
    html/topics/, html/terms/, html/guide/   every page under docs/, as a web page
    html/vendor/                      the fonts and MathJax, downloaded once
    html/figures/, html/logo/         images used by the pages

Every page opens in any browser and needs nothing installed. Links between
pages are rewritten to point at the other pages of the site; links to files
that are not pages (a script, the licence) point at the file on GitHub.

The Python pages come from the committed .ipynb notebooks. The R pages come
from the .nb.html files made by tools/build_notebooks.sh (they are not
committed, so run that first). tools/render_notebooks.py turns both into the
same plain HTML, and docs/_site.css gives every page one look. The reading pages are made by pandoc in the course R image.
Everything runs in Docker as your own user.

    python3 tools/build_html.py            # the whole site
    python3 tools/build_html.py python     # only the Python pages (plus the rest)
    python3 tools/build_html.py r          # only the R pages (plus the rest)
"""
import base64
import collections
import hashlib
import html
import io
import json
import os
import pathlib
import posixpath
import re
import shutil
import subprocess
import sys
import tarfile
import unicodedata
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build_site  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "html"
SITE = "https://bhagesh-h.github.io/Bioinformatics/"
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
        if attr == "src" and re.fullmatch(r"\w+/\d+\.png", target):
            return m.group(0)                       # a notebook figure, saved next to its page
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
# The fonts and the formula program (MathJax) are part of the site, so a page asks
# no other server for anything. They are downloaded once, at these versions, and
# compared with the checksum the npm registry gives for each package.
NPM = "https://registry.npmjs.org/"
VENDOR = [
    ("mathjax", "mathjax/-/mathjax-3.2.2.tgz",
     "Bt+SSVU8eBG27zChVewOicYs7Xsdt40qm4+UpHyX7k0/O9NliPc+x77k1/FEsPsjKPZGJvtRZM1vO+geW0OhGw==",
     r"LICENSE|es5/tex-chtml\.js|es5/input/tex/extensions/\w+\.js|es5/output/chtml/fonts/woff-v2/\w+(-\w+)?\.woff"),
    ("courier-prime", "@fontsource/courier-prime/-/courier-prime-5.2.5.tgz",
     "je73pcLzFavKXNPBZP07paiTqK3DS5wUl3JDpcsxrBbVGtznK975WwEIZ+Bd8zC2eCebPJVkddJAY8qQMv2TBQ==",
     r"LICENSE|(400|400-italic|700)\.css|files/[\w-]+-(400-normal|400-italic|700-normal)\.woff2"),
    ("special-elite", "@fontsource/special-elite/-/special-elite-5.2.5.tgz",
     "QsRlePOb2e6JEwuqZMv76TXiV0nkiCNgiy8LmOTAnhQ2ni5eC1BtTpvsyKeVQ3PZr7ib1N6TsIqAuNc+V9gILQ==",
     r"LICENSE|400\.css|files/[\w-]+\.woff2"),
]


def build_vendor():
    """html/vendor/: MathJax, the two fonts, and fonts.css. Kept between builds."""
    done, versions = OUT / "vendor" / "versions.txt", "".join(f"{path}\n" for _, path, _, _ in VENDOR)
    if done.exists() and done.read_text() == versions:
        return
    shutil.rmtree(OUT / "vendor", ignore_errors=True)
    css = ""
    for name, path, checksum, wanted in VENDOR:
        with urllib.request.urlopen(NPM + path, timeout=120) as answer:
            data = answer.read()
        if base64.b64encode(hashlib.sha512(data).digest()).decode() != checksum:
            raise SystemExit(f"{path}: the download does not match its checksum")
        with tarfile.open(fileobj=io.BytesIO(data)) as package:
            for member in package:
                inside = member.name.removeprefix("package/")
                if not member.isfile() or not re.fullmatch(wanted, inside):
                    continue
                content = package.extractfile(member).read()
                if inside.endswith(".css"):         # the .woff copies are for very old browsers
                    text = re.sub(r",\s*url\([^)]*\.woff\) format\('woff'\)", "", content.decode())
                    css += text.replace("url(./", f"url({name}/") + "\n"
                    continue
                file = OUT / "vendor" / name / inside
                file.parent.mkdir(parents=True, exist_ok=True)
                file.write_bytes(content)
    (OUT / "vendor" / "fonts.css").write_text(css, encoding="utf-8")
    done.write_text(versions)


NODES = {n["id"]: n for n in build_site.collect()["nodes"]}


# A plain page (reading material, notebook lists) in the course map's design.
PAGE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title} | Statistics for Bioinformatics</title>
{about}
<link rel="icon" type="image/png" href="{base}logo/favicon.png">
<link rel="stylesheet" href="{base}vendor/fonts.css">
{mathjax}
<link rel="stylesheet" href="{base}site.css">
<script defer src="{base}site.js"></script>
</head>
<body{data}>
<div class="wrap">
<header>
  <a class="home" href="{base}index.html"><img src="{base}logo/logo-photocopy.png" alt="">Statistics for Bioinformatics</a>
  <nav aria-label="Course">{nav}</nav>
  <form class="search" action="{base}index.html" role="search"><input type="search" name="q"
    placeholder="Search the course..." aria-label="Search the course"></form>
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

# Formulas are sized to match the text, so they wait until the text font is there.
MATHJAX = """<script>window.MathJax={tex:{inlineMath:[['$','$'],['\\\\(','\\\\)']],
displayMath:[['$$','$$'],['\\\\[','\\\\]']]},
startup:{pageReady:()=>document.fonts.load('16px "Courier Prime"').catch(()=>0)
.then(()=>MathJax.startup.defaultPageReady())}};</script>
<script defer src="BASEvendor/mathjax/es5/tex-chtml.js"></script>"""


ABOUT = "Statistics for biological data, in R and Python: every module is a notebook you can read or run."


def first_words(body, limit=170):
    """The first real paragraph of a page as plain text, for search engines and link previews."""
    for p in re.findall(r"<p>(.*?)</p>", body, flags=re.S):
        text = re.sub(r"<[^>]+>", "", re.sub(r"^\s*<strong>In words\.</strong>|<sup>.*?</sup>", "", p))
        text = re.sub(r"\\\((.+?)\\\)|\$([^$]+)\$", lambda m: build_site.plain_math(m.group(1) or m.group(2)),
                      html.unescape(text), flags=re.S)
        text = " ".join(text.split())
        whole = text.endswith((".", "?", "!", ")")) and not re.search(r"\\|\^[a-z]", text)
        if len(text) > 40 and whole and not text.startswith(("Notebook", "All notebooks in one list")):
            return text if len(text) <= limit else text[:limit].rsplit(" ", 1)[0].rstrip(",;:.") + " ..."
    return ABOUT


def head_about(page, title, text):
    """Description, address and link preview of a page."""
    title, text = html.escape(title), html.escape(text)
    return (f'<meta name="description" content="{text}">\n<link rel="canonical" href="{SITE}{page}">\n'
            f'<meta property="og:title" content="{title}">\n<meta property="og:description" content="{text}">\n'
            f'<meta property="og:type" content="article">\n<meta property="og:url" content="{SITE}{page}">\n'
            '<meta property="og:site_name" content="Statistics for Bioinformatics">\n'
            f'<meta property="og:image" content="{SITE}logo/logo-photocopy.png">\n'
            '<meta name="twitter:card" content="summary">')


def plain_page(page, title, body, math=False, section=None, data="", about=None):
    """Write one page. `section` is the menu entry to mark when it is not the page itself;
    `data` is extra attributes of <body> for docs/_site.js; `about` describes the page."""
    base = posixpath.relpath(".", posixpath.dirname(page) or ".") + "/"
    base = "" if base == "./" else base
    if page == "404.html":                  # shown at any address, so its links start at the top
        base = SITE.split("github.io")[1]
        about = '<meta name="robots" content="noindex">'
    else:
        about = head_about(page, title, about or first_words(body))
    items = [("index.html", "Modules"), ("contents.html", "Topics and terms"),
             ("guide/how-to-study.html", "How to study")]
    nav = " ".join(f'<a href="{base}{href}"' + (' aria-current="page"' if href == (section or page) else "")
                   + f">{name}</a>" for href, name in items)
    out = OUT / page
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(PAGE.format(title=html.escape(title), about=about, base=base,
                               mathjax=MATHJAX.replace("BASE", base) if math else "", nav=nav, body=body, data=data),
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


MODULE_IDS = {n["key"]: n for n in NODES.values()}


def link_modules(body, starts, address):
    """In the paragraphs that contain one of `starts`, turn module numbers into links.

    address(node) gives the link for a module, relative to the page."""
    def one(m):
        node = MODULE_IDS.get(m.group(1))
        return (f'<a href="{address(node)}" title="{node["title"]}">{m.group(1)}</a>' if node else m.group(0))

    def paragraph(m):
        text = m.group(0)
        at = min((text.find(s) for s in starts if s in text), default=-1)
        if at < 0:
            return text
        end = text.find("Reading order", at)
        end = len(text) if end < 0 else end
        part = re.sub(r"<code>(\w+)</code>", one, text[at:end])
        # the applied notebooks write "08 (many tests), 13 (counts)" without code marks
        part = re.sub(r"(?<=[>,] )(\d\d[ab]?)(?= \()", one, part)
        return text[:at] + part + text[end:]

    return re.sub(r"<p>.*?</p>", paragraph, body, flags=re.S)


def add_contents(body):
    """Give every section an address and return (body, "On this page" list)."""
    used, entries = set(), []

    def number(m):
        level, inner = m.group(1), m.group(3)
        text = html.unescape(re.sub(r"<[^>]+>", "", inner)).strip()
        name = base = re.sub(r"[^a-z0-9]+", "-", text.lower()).strip("-") or "section"
        n = 2
        while name in used:
            name, n = f"{base}-{n}", n + 1
        used.add(name)
        entries.append((level, name, re.sub(r"</?a\b[^>]*>", "", inner).strip()))
        return f'<h{level} id="{name}">{inner}</h{level}>'

    body = re.sub(r"<h([23])\b([^>]*)>(.*?)</h\1>", number, body, flags=re.S)
    rows = "".join(f'<li class="l{level}"><a href="#{name}">{text}</a></li>' for level, name, text in entries)
    return body, (f'<details class="toc" id="toc"><summary>On this page</summary>'
                  f'<nav aria-label="On this page"><ol>{rows}</ol></nav></details>\n')


def notebook_page(lang, track, stem, body):
    """The page around one notebook: its title, the switch between the languages, links."""
    page = f"{lang}/{track}/{stem}.html"
    folder, end, script = (("statsPy", ".ipynb", ".py") if lang == "python" else ("statsR", ".nb.html", ".R"))
    body = rewrite_links(body, f"{folder}/notebooks/{track}/{stem}{end}", page)
    title = module_title(ROOT / folder / track / (stem + script))
    # one main title per page: a notebook in two parts keeps "Part B" as a section
    first, *rest = re.split(r"(?=<h1)", body)[1:]
    body = first + "".join(re.sub(r"(</?)h1", r"\1h2", part) for part in rest)
    body = link_modules(body, ("Assumes:", "Core modules used:"),
                        lambda n: f'../{n["track"]}/{n["id"]}.html')
    body, contents = add_contents(body)
    body = body.replace("</h1>", "</h1>\n" + contents, 1)
    switch = "".join(f'<span aria-current="page">{name}</span>' if code == lang else
                     f'<a href="../../{code}/{track}/{stem}.html">{name}</a>'
                     for code, name in (("python", "Python"), ("r", "R")))
    maths = NODES[stem]["math"] if stem in NODES else ""
    bar = (f'<div class="nbbar"><span class="lang" role="group" aria-label="Language">{switch}</span>'
           + (f'<a href="../../topics/{maths}.html">The maths</a>' if maths else "")
           + '<button type="button" id="toggle-code" hidden>Hide the code</button></div>\n')
    name = "Python" if lang == "python" else "R"
    about, learn = f"A worked notebook in {name}", NODES[stem]["learn"] if stem in NODES else []
    for i, item in enumerate(learn):        # as many points as fit
        item = html.unescape(re.sub(r"<[^>]+>", "", item))
        if len(about) + len(item) > 170:
            break
        about += (": " if i == 0 else " " if about.endswith("?") else "; ") + item
    done = ('\n<p class="done" id="done" hidden><span aria-live="polite"></span>'
            '<button type="button">Mark as read</button>'
            f'<a href="{REPO_URL}{folder}/{track}/{stem}{script}">The script</a></p>')
    plain_page(page, f"{title} ({name})", bar + body + done, math=True, section="index.html",
               data=f' data-module="{stem}" data-lang="{lang}"', about=about + ("" if about.endswith("?") else "."))


def build_notebooks(lang):
    """Render every notebook of one language (tools/render_notebooks.py, in Docker)."""
    out = f"html/{lang}"
    shutil.rmtree(ROOT / out, ignore_errors=True)
    docker(PY_IMAGE, f"python3 tools/render_notebooks.py {lang} {out}")
    pages = []
    for track, _ in TRACKS:
        for f in sorted((OUT / lang / track).glob("*.html"), key=sort_key):
            notebook_page(lang, track, f.stem, f.read_text(encoding="utf-8"))
            pages.append((track, f.stem))
    if lang == "r" and not pages:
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
    plain_page(f"{lang}/index.html", f"{name} notebooks", body, section="index.html")


# ---------------------------------------------------------------- reading
def build_reading():
    """Render the README and every docs/ page with pandoc, in the R image."""
    tmp = OUT / ".pandoc"
    tmp.mkdir(parents=True, exist_ok=True)
    for folder in PAGE_FOLDERS:                     # no pages left over from an older build
        shutil.rmtree(OUT / folder, ignore_errors=True)
    pages = reading_pages()
    listing = tmp / "list.txt"
    listing.write_text("".join(f"{md}\thtml/.pandoc/{i}.html\n" for i, (md, _) in enumerate(pages)))
    docker(R_IMAGE, "while IFS=$'\\t' read -r md out; do pandoc -f gfm+tex_math_dollars+footnotes "
                    "-t html --mathjax --wrap=none -o \"$out\" \"$md\"; done < html/.pandoc/list.txt")
    for i, (md, page) in enumerate(pages):
        body = (tmp / f"{i}.html").read_text(encoding="utf-8")
        body = rewrite_links(body, md, page)
        if page.startswith("terms/"):
            body = link_modules(body, ("Where it appears.",), lambda n: f'../index.html#{n["key"]}')
        body = re.sub(r"<table>", '<div class="table-wrap"><table>', body)
        body = body.replace("</table>", "</table></div>")
        title = (ROOT / md).read_text(encoding="utf-8").split("\n", 1)[0].lstrip("# ").strip()
        if md == "README.md":
            title = "All topics and terms"
            body = re.sub(r'<h1[^>]*>.*?</h1>', "<h1>All topics and terms</h1>", body, count=1, flags=re.S)
            # the README tells GitHub readers where the site is; here they are on it
            body = body.replace("</h1>", '</h1>\n<p>All notebooks in one list: <a href="python/index.html">Python</a>, '
                                '<a href="r/index.html">R</a>.</p>', 1)
            body = re.sub(r'\s*<strong>Read it online:</strong>.*?(?=</p>)', "", body, count=1, flags=re.S)
        plain_page(page, re.sub(r"<[^>]+>", "", title), body, math=True)
    shutil.rmtree(tmp)
    return len(pages)


# ---------------------------------------------------------------- search
def simple(text):
    """Text as the search compares it: small letters, no accents or signs, one
    spelling for -ise/-ize, no plural s. docs/_template.html does the same to
    what the reader types; keep the two in step."""
    text = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode().lower()
    words = re.sub(r"[^a-z0-9]+", " ", text).split()
    words = [re.sub(r"is(ation|ed|e|ing|er)$", r"iz\1", w) for w in words]
    return " ".join(re.sub(r"(?<=[a-z]{3})(?<!s)s$", "", w) for w in words)


def page_text(page):
    """(headings, all words) of a finished page, without its code, menus and formulas."""
    text = (OUT / page).read_text(encoding="utf-8").split("<main>")[1].split("</main>")[0]
    text = re.sub(r'<div class="code">.*?</div>|<pre class="out">.*?</pre>|<details class="toc".*?</details>'
                  r'|<div class="nbbar">.*?</div>|\$\$.*?\$\$|\\\[.*?\\\]', " ", text, flags=re.S)
    # short formulas as words, so that a search for EC50 or R2 finds them
    text = re.sub(r"\$([^$<]{1,60})\$|\\\((.{1,60}?)\\\)",
                  lambda m: build_site.plain_math(html.unescape(m.group(1) or m.group(2))), text)
    strip = lambda h: html.unescape(re.sub(r"<[^>]+>", " ", h))
    heads = " ".join(strip(h) for h in re.findall(r"<h[23]\b[^>]*>(.*?)</h[23]>", text, flags=re.S))
    return heads, strip(text.split('<h2 id="sources">')[0])


def build_search():
    """html/search.js: the words of every term, topic, guide page and module."""
    entries = []
    for md, page in reading_pages():
        if page == "contents.html":
            continue
        title = (ROOT / md).read_text(encoding="utf-8").split("\n", 1)[0].lstrip("# ").strip()
        heads, words = page_text(page)
        if not page.startswith("terms/"):
            entries.append(["page", title, page, simple(heads), simple(words)])
        else:
            entries.append(["term", title, page, "", simple(words)])
    for n in NODES.values():
        heads = words = ""
        for lang in ("python", "r"):
            page = f'{lang}/{n["track"]}/{n["id"]}.html'
            if (OUT / page).exists():
                h, w = page_text(page)
                heads, words = f"{heads} {h}", f"{words} {w}"
        entries.append(["module", html.unescape(n["title"]), n["id"], simple(heads), simple(words)])
    # keep each word once per page, and drop words that are on most pages
    count = collections.Counter(w for e in entries for w in set(e[4].split()))
    common = {w for w, c in count.items() if c > 0.6 * len(entries)}
    for e in entries:
        e[3] = " ".join(dict.fromkeys(e[3].split())) if e[0] == "module" else e[3]
        e[4] = " ".join(sorted(w for w in set(e[4].split()) - common if len(w) > 1 and not w.isdigit()))
    (OUT / "search.js").write_text("window.SEARCH=" + json.dumps(entries, separators=(",", ":")) + ";\n",
                                   encoding="utf-8")
    print(f"search: {len(entries)} pages, {(OUT / 'search.js').stat().st_size // 1024} KB")


# ---------------------------------------------------------------- the rest
def build_extras():
    """The page for a wrong address, and the list of all pages for search engines."""
    base = SITE.split("github.io")[1]
    plain_page("404.html", "Page not found", f"""<h1>This page does not exist</h1>
<p>The link may be old, or the address may have a typing error. Search for the topic above, or go to
<a href="{base}index.html">all modules</a> or <a href="{base}contents.html">all topics and terms</a>.</p>""")
    pages = sorted(p.relative_to(OUT).as_posix() for p in OUT.rglob("*.html") if p.name != "404.html")
    rows = "".join(f"<url><loc>{SITE}{'' if p == 'index.html' else p}</loc></url>\n" for p in pages)
    (OUT / "sitemap.xml").write_text('<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns='
                                     f'"http://www.sitemaps.org/schemas/sitemap/0.9">\n{rows}</urlset>\n')


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    OUT.mkdir(exist_ok=True)
    build_vendor()
    for lang in ("python", "r"):
        if which in ("all", lang):
            pages = build_notebooks(lang)
            write_list(lang, pages)
            print(f"{lang}: {len(pages)} pages")
    print(f"reading: {build_reading()} pages")
    for folder in ("figures", "logo"):
        shutil.rmtree(OUT / folder, ignore_errors=True)
        shutil.copytree(ROOT / "docs" / folder, OUT / folder)
    for name in ("site.css", "site.js"):
        shutil.copyfile(ROOT / "docs" / f"_{name}", OUT / name)
    build_site.write(str(OUT / "index.html"))
    build_search()
    build_extras()
    (OUT / ".nojekyll").write_text("")
    print("Open html/index.html in your browser.")


if __name__ == "__main__":
    main()
