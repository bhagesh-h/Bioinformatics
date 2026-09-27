#!/usr/bin/env python3
"""Generate cheatsheet.md: notation, definitions, and every numbered equation.

The cheat sheet is a LOOKUP CARD, not a second textbook. It carries only three
things, all extracted so the files cannot disagree:

  1. notation      - the Notation table of `stats.md`
  2. definitions   - every `glossary.md` entry: its "In words" text and its
                     first formula
  3. equations     - every numbered equation of `stats.md`, with the "where"
                     paragraph that defines its symbols

Run after editing `stats.md` or `glossary.md`. `tools/check_docs.py` verifies
the committed file matches what this produces.
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STATS = os.path.join(ROOT, "stats.md")
GLOSSARY = os.path.join(ROOT, "glossary.md")
OUT = os.path.join(ROOT, "cheatsheet.md")

PREAMBLE = """# Cheat sheet

Notation, definitions, and every numbered equation in `stats.md`, on one page.

This file is **generated** by `tools/build_cheatsheet.py` from `stats.md` and
`glossary.md`. Edit those documents, not this one. Each definition links to its
full glossary entry (with an example, a picture, and Python and R code).

Equation numbers are the same in both files, and a module's number is its
topic number, so `(24.3)` is Topic 24 in `stats.md` and
`statsPy/bioinformatics/24_*.py` / `statsR/bioinformatics/24_*.R` in code.
"""

def table(name, start, stop):
    """Lift a markdown table verbatim from between two headings."""
    src = open(STATS, encoding="utf-8").read()
    block = re.search(re.escape(start) + r"(.*?)" + re.escape(stop), src, re.S)
    if not block:
        return []
    return [l for l in block.group(1).split("\n") if l.startswith("|")]


def flat(text):
    """One table-cell line: links become their text, newlines become spaces."""
    text = re.sub(r"!\[[^\]]*\]\([^)]*\)", "", text)
    text = re.sub(r"\[\^[^\]]+\]", "", text)
    text = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", text)
    return " ".join(text.split()).replace("|", r"\|")


def glossary():
    """[(section, [(term, anchor, in_words, formula), ...]), ...]"""
    src = open(GLOSSARY, encoding="utf-8").read()
    out = []
    for sec in re.split(r"(?m)^(?=# \d+\. )", src)[1:]:
        title = sec.split("\n", 1)[0][2:].strip()
        rows = []
        for ent in re.split(r"(?m)^(?=### )", sec)[1:]:
            term = ent.split("\n", 1)[0][4:].strip()
            anchor = re.sub(r"\s", "-", re.sub(r"[^\w\s-]", "", term.lower()))
            words = re.search(r"\*\*In words\.\*\*(.*?)(?=\n\*\*[A-Z]|\Z)", ent, re.S)
            formula = re.search(r"\*\*Formula\.\*\*.*?\$\$(.*?)\$\$", ent, re.S)
            rows.append((term, anchor, flat(words.group(1)) if words else "",
                         " ".join(formula.group(1).split()) if formula else ""))
        out.append((title, rows))
    return out


def where_clause(src, start, end):
    """The prose that defines an equation's symbols: the "where" paragraph after
    it (possibly after a run of further equations it shares with), else the
    lead-in sentence before it, else a continuation sentence after it."""
    paras = [p.strip() for p in re.split(r"\n\s*\n", src[end:end + 6000])]
    paras = [p for p in paras if p]
    for p in paras[:4]:
        if p.startswith("$$"):
            continue
        if p.startswith(("where ", "This is (")):
            return flat(p)
        break
    lead = [p.strip() for p in re.split(r"\n\s*\n", src[max(0, start - 3000):start]) if p.strip()]
    if lead and not lead[-1].startswith(("$$", "#", "|", "!")) and "$" in lead[-1]:
        text = re.sub(r"^\*\*[^*]+\*\*\s*", "", lead[-1])
        text = re.sub(r"^\d+\.\s+\*\*[^*]+\*\*\s*", "", text)
        return flat(text)
    if paras and re.match(r"(with|so|which|is|and|for|giving|whose) ", paras[0]):
        return flat(paras[0])
    return ""


def equations():
    """(tag, label, latex) for every tagged display equation, in document order."""
    src = open(STATS, encoding="utf-8").read()
    lines = src.split("\n")
    # index each line -> (part, topic number, topic title)
    part, tnum, ttitle = "", None, ""
    where = []
    for ln in lines:
        m = re.match(r"^# (Part [^:]*)", ln)
        if m:
            part = m.group(1).strip()
        m = re.match(r"^## Topic (\d+): (.+)", ln)
        if m:
            tnum, ttitle = int(m.group(1)), m.group(2).strip()
        elif re.match(r"^# Part 0", ln):
            tnum, ttitle = 0, "Starting from zero"
        where.append((part, tnum, ttitle))

    out = []
    pat = re.compile(r"\$\$((?:(?!\$\$).)*?)\\tag\{([\d.]+[a-z]?)\}\s*\$\$", re.S)
    for m in pat.finditer(src):
        line_no = src[:m.start()].count("\n")
        part, tnum, ttitle = where[min(line_no, len(where) - 1)]
        latex = " ".join(m.group(1).split()).rstrip(",.")
        # nearest preceding bold lead-in, e.g. "**Weighted BH.** ..."
        before = src[max(0, m.start() - 700):m.start()]
        labs = re.findall(r"\*\*([A-Z][^*]{2,60}?)\.?\*\*", before)
        label = labs[-1].rstrip(".:") if labs else ""
        out.append((m.group(2), label, latex, part, tnum, ttitle,
                    where_clause(src, m.start(), m.end())))
    return out


def main():
    notation = table("notation", "## Notation", "**Vectors are columns.**")
    sections = glossary()
    eqs = equations()

    doc = [PREAMBLE, "", "---", "", "## 1. Notation", ""]
    doc += notation
    doc += ["",
            "**Vectors are columns.** `x^T y` is a scalar (inner product); "
            "`x y^T` is a matrix (outer product).", "",
            "---", "", "## 2. Definitions", "",
            "In the order of `glossary.md`, which is the order you meet them. "
            "Click a term for its example, picture and code.", ""]
    n_terms = 0
    for title, rows in sections:
        doc += ["", f"### 2.{title}", "", "| Term | In words | Formula |", "|---|---|---|"]
        for term, anchor, words, formula in rows:
            cell = "$" + formula.replace("|", r"\|") + "$" if formula else ""
            doc.append(f"| [{term}](glossary.md#{anchor}) | {words} | {cell} |")
            n_terms += 1

    doc += ["", "---", "", "## 3. Equations", "",
            f"All {len(eqs)} numbered equations from `stats.md`, in document "
            "order, each with the sentence that defines its symbols. The number "
            "is the topic number.", ""]
    cur = None
    for tag, label, latex, part, tnum, ttitle, where in eqs:
        head = f"Part 0: Starting from zero" if tnum == 0 else f"Topic {tnum}: {ttitle}"
        if head != cur:
            doc += ["", f"### {head}", "",
                    "| Eq. | Name | Formula | Symbols |", "|---|---|---|---|"]
            cur = head
        safe = latex.replace("|", r"\|")
        doc.append(f"| ({tag}) | {label} | $" + safe + f"$ | {where} |")
    doc.append("")

    open(OUT, "w", encoding="utf-8").write("\n".join(doc))
    print(f"cheatsheet.md: {len(notation)-2} notation rows, "
          f"{n_terms} definitions, {len(eqs)} equations, "
          f"{sum(1 for e in eqs if e[-1])} with symbol definitions")
    return 0


if __name__ == "__main__":
    sys.exit(main())
