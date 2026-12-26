#!/usr/bin/env python3
"""Fast consistency checks that need nothing but the standard library.

Run locally or in CI. The slow, authoritative checks are the Docker suites in
tools/run_*_tests.sh; these catch the cheap
mistakes in seconds:

  1. every Python module compiles
  2. every in-document heading link resolves
  3. every footnote reference has a definition
  4. every relative file link points at a file that exists
  5. the generated lists and tables are up to date, every term is linked at
     its first use, every equation is explained and numbered once
  6. no formula is split so that the web pages would print it as raw code
  7. the home page of the site can be built from the module headers
"""
import glob
import os
import re
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DOCS = ["README.md"] + sorted(os.path.relpath(p, ROOT) for p in glob.glob(f"{ROOT}/docs/*/*.md"))
fail = []


def slug(heading):
    s = heading.strip().lower()
    s = re.sub(r"[^\w\s-]", "", s)
    return re.sub(r"\s", "-", s)


def check_python():
    bad = []
    for f in glob.glob(f"{ROOT}/statsPy/*/*.py") + glob.glob(f"{ROOT}/tools/*.py"):
        if "/notebooks/" in f:
            continue
        try:
            # compile() parses without writing a .pyc anywhere.
            compile(open(f, encoding="utf-8").read(), f, "exec")
        except SyntaxError as e:
            bad.append(f"{os.path.relpath(f, ROOT)}:{e.lineno}: {e.msg}")
    return bad


def check_markdown():
    bad = []
    for rel in DOCS:
        path = os.path.join(ROOT, rel)
        if not os.path.exists(path):
            bad.append(f"{rel}: missing")
            continue
        text = open(path, encoding="utf-8").read()
        heads = {slug(m) for m in re.findall(r"^#{1,6}\s+(.*)$", text, re.M)}
        titles = re.findall(r"^# .+$", re.sub(r"```.*?```", "", text, flags=re.S), re.M)
        if len(titles) != 1:
            bad.append(f"{rel}: {len(titles)} page titles (lines starting with '# '), expected 1")
        for link in re.findall(r"\]\(#([^)]+)\)", text):
            if link not in heads:
                bad.append(f"{rel}: heading link #{link} does not resolve")
        refs = set(re.findall(r"\[\^([A-Za-z0-9_-]+)\](?!:)", text))
        defs = set(re.findall(r"^\[\^([A-Za-z0-9_-]+)\]:", text, re.M))
        for r in sorted(refs - defs):
            bad.append(f"{rel}: footnote [^{r}] has no definition")
        base = os.path.dirname(path)
        for link in re.findall(r"\]\(([^)#][^)]*)\)", text):
            if link.startswith(("http", "mailto")):
                continue
            target = os.path.join(base, link.split("#")[0])
            if not os.path.exists(target):
                bad.append(f"{rel}: file link {link} does not exist")
            elif "#" in link and target.endswith(".md"):
                anchor = link.split("#", 1)[1]
                other = open(target, encoding="utf-8").read()
                if anchor not in {slug(m) for m in re.findall(r"^#{1,6}\s+(.*)$", other, re.M)}:
                    bad.append(f"{rel}: link {link} points at a heading that does not exist")
    return bad


def check_site():
    """The course map (html/index.html, built by CI) reads every module header."""
    r = subprocess.run([sys.executable, os.path.join(ROOT, "tools/build_site.py"), "--check"],
                       capture_output=True, text=True)
    return [] if r.returncode == 0 else [r.stderr.strip() or r.stdout.strip()]


def check_crossref():
    """The README lists, the guide tables, the topic pages' Notebook and nav
    lines, and the reading-order line in every module must match
    tools/build_crossref.py output."""
    paths = [os.path.join(ROOT, p) for p in DOCS]
    paths += glob.glob(os.path.join(ROOT, "statsPy", "*", "*.py")) + glob.glob(os.path.join(ROOT, "statsR", "*", "*.R"))
    paths = [p for p in paths if "notebooks" not in p and "biostat" not in p]
    before = {p: open(p, encoding="utf-8").read() for p in paths}
    run = subprocess.run([sys.executable, os.path.join(ROOT, "tools/build_crossref.py")],
                         capture_output=True, text=True)
    if run.returncode:
        return [(run.stdout + run.stderr).strip()]
    stale = [os.path.relpath(p, ROOT) for p in paths
             if open(p, encoding="utf-8").read() != before[p]]
    if stale:
        return [f"{n}: cross-reference lines were stale "
                f"(now rewritten by tools/build_crossref.py)" for n in stale]
    return []


def check_glossary_links():
    """Every glossary term is linked at its first use on each topic page
    and in each module's notebook prose."""
    r = subprocess.run([sys.executable, os.path.join(ROOT, "tools/link_glossary.py"),
                        "--check"], capture_output=True, text=True)
    out = [r.stdout.strip()] if r.returncode else []
    r = subprocess.run([sys.executable, os.path.join(ROOT, "tools/link_glossary.py"),
                        "--modules", "--check"], capture_output=True, text=True)
    return out + ([r.stdout.strip()] if r.returncode else [])


def check_equation_symbols():
    """Each display equation on a topic page is followed by prose (a 'where'
    clause or an explanation), never directly by a heading or the page end."""
    problems = []
    for path in sorted(glob.glob(os.path.join(ROOT, "docs", "topics", "*.md"))):
        text = open(path, encoding="utf-8").read()
        for m in re.finditer(r"\\tag\{([\d.]+[a-z]?)\}\s*\$\$\n+(#+ |<!-- BEGIN crossref:nav)", text):
            problems.append(f"{os.path.relpath(path, ROOT)}: equation ({m.group(1)}) is not explained")
    tags = {}
    for path in glob.glob(os.path.join(ROOT, "docs", "topics", "*.md")):
        for t in re.findall(r"\\tag\{([^}]+)\}", open(path, encoding="utf-8").read()):
            tags.setdefault(t, []).append(os.path.basename(path))
    problems += [f"equation ({t}) is numbered twice: {', '.join(f)}" for t, f in tags.items() if len(f) > 1]
    return problems


def check_formula_lines():
    """No line inside $$...$$ starts with '-', '+' or '*': the site's converter
    would read it as a bullet point and print the formula as raw code."""
    problems = []
    for rel in DOCS:
        text = open(os.path.join(ROOT, rel), encoding="utf-8").read()
        for m in re.finditer(r"\$\$(.+?)\$\$", text, re.S):
            if re.search(r"\n\s*[-+*] ", m.group(1)):
                line = text[:m.start()].count("\n") + 1
                problems.append(f"{rel}:{line}: a formula line starts with - + or *; join it to the line above")
    return problems


def check_module_numbering():
    """A module's number must equal the topic it declares."""
    problems = []
    for sub in ("core", "bioinformatics"):
        d = os.path.join(ROOT, "statsPy", sub)
        for fn in sorted(os.listdir(d)):
            if not fn.endswith(".py"):
                continue
            stem = fn[:-3]
            mid = stem.split("_")[0]
            if mid in ("00",):                      # setup has no topic
                continue
            txt = open(os.path.join(d, fn), encoding="utf-8").read()
            m = re.search(r"Curriculum link:\*{0,2}\s*(.+)", txt)
            if not m:
                problems.append(f"{sub}/{fn}: no Curriculum link")
                continue
            head = re.sub(r"\(\d+\.\d+\)", "", m.group(1).split("equation")[0])
            topics = re.findall(r"\b(\d+)\b", head)
            if str(int(mid.rstrip("ab"))) not in topics:
                problems.append(
                    f"{sub}/{fn}: numbered {mid} but declares Topic(s) "
                    f"{', '.join(topics) or '?'}")
            r = os.path.join(ROOT, "statsR", sub, stem + ".R")
            if not os.path.exists(r):
                problems.append(f"statsR/{sub}/{stem}.R: missing R counterpart")
    return problems


for name, fn in [("python compiles", check_python),
                 ("markdown links", check_markdown),
                 ("module numbering", check_module_numbering),
                 ("cross-reference tables", check_crossref),
                 ("glossary links", check_glossary_links),
                 ("equations explained", check_equation_symbols),
                 ("formulas in one piece", check_formula_lines),
                 ("site in sync", check_site)]:
    problems = fn()
    print(f"{'ok  ' if not problems else 'FAIL'}  {name}"
          f"{'' if not problems else f' ({len(problems)})'}")
    fail += problems

if fail:
    print()
    for f in fail[:25]:
        print("  " + f)
    sys.exit(1)
print("\nall checks passed")
