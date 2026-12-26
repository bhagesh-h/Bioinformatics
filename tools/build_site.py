#!/usr/bin/env python3
"""Write the course map, the home page of the web site, from the module headers.

The map is a view of the modules, the same way the notebooks are. Every node,
title, description and dependency edge is read out of the `.py` headers, so the
page cannot drift from the code. The design lives in docs/_template.html.
tools/build_html.py calls this to write html/index.html; on its own:

    python3 tools/build_site.py            # writes html/index.html
    python3 tools/build_site.py --check    # only check that the headers parse

It needs nothing but the standard library.
"""
import glob
import html
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_crossref import READING_ORDER  # noqa: E402

TRACKS = ["foundations", "core", "bioinformatics", "case_studies"]
def _valid_keys():
    """Module ids that a dependency line may legitimately name.

    Derived from the tree rather than hardcoded: a hardcoded range silently
    drops edges for any module added later, which is how 41-46 went unlinked.
    """
    out = set()
    for track in TRACKS:
        for p in glob.glob(f"{ROOT}/statsPy/{track}/*.py"):
            out.add(os.path.basename(p)[:-3].split("_")[0])
    return out
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


SYMBOLS = {"alpha": "\u03b1", "beta": "\u03b2", "tau": "\u03c4", "omega": "\u03c9", "lambda": "\u03bb", "rho": "\u03c1",
           "pi": "\u03c0", "sigma": "\u03c3", "mu": "\u03bc", "varepsilon": "\u03b5", "Delta": "\u0394", "phi": "\u03c6"}
DIGITS = {"^": "\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079",
          "_": "\u2080\u2081\u2082\u2083\u2084\u2085\u2086\u2087\u2088\u2089"}


def plain_math(tex):
    """Short LaTeX as readable text: '\\\\hat\\\\pi_0' becomes a pi with a small 0."""
    tex = re.sub(r"\\(?:hat|mathbf|boldsymbol|mathrm|text)(?![A-Za-z])\s*", "", tex)
    tex = re.sub(r"\\([A-Za-z]+)", lambda m: SYMBOLS.get(m.group(1), m.group(1)), tex)
    tex = re.sub(r"([_^])(\d|\{\d+\})",
                 lambda m: "".join(DIGITS[m.group(1)][int(d)] for d in m.group(2).strip("{}")), tex)
    return re.sub(r"[{}]", "", tex)


def clean(text):
    """Strip the light markup and LaTeX that headers use, for plain-text display."""
    text = re.sub(r"\$([^$]*)\$", lambda m: plain_math(m.group(1)), text)
    text = re.sub(r"\*\*|\*|`", "", text)
    text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text)
    return re.sub(r"\s+", " ", text).strip()


def learn_list(text):
    """What a module teaches: the first column of its "What you will learn" table."""
    m = re.search(r"^# ## What you will learn\n(.*?)(?=^# %%|^# ## )", text, re.M | re.S)
    items = []
    for line in (m.group(1) if m else "").split("\n"):
        cells = re.split(r"(?<!\\)\|", line.lstrip("# ").strip())
        if len(cells) < 3 or re.fullmatch(r"[\s:-]*", cells[1]):
            continue
        item = clean(cells[1])
        item = re.sub(r"(?:,| and)?\s*\(?\beqs?\. ?\([\d.]+[a-z]?\)(?:(?:-|, | and )\([\d.]+[a-z]?\))*\)?", "", item)
        items.append(re.sub(r"\s+", " ", item).strip(" ,;:"))
    if items:
        return items[1:]                                  # the first row is the table header
    return [clean(h) for h in re.findall(r"^# ## Step \d+: (.+)$", text, re.M)]


def math_anchors():
    """Map 'Topic 13' and '0.4' to the file stem of that topic page."""
    out = {}
    for path in sorted(glob.glob(f"{ROOT}/docs/topics/*.md")):
        with open(path, encoding="utf-8") as f:
            title = f.readline().lstrip("# ").strip()
        m = re.match(r"(Topic \d+):|(0\.\d+) ", title)
        if m:
            out[m.group(1) or m.group(2)] = os.path.basename(path)[:-3]
    return out


def math_link(topic, anchors):
    """The topic page for the first topic or section a header names."""
    m = re.search(r"Topics? (\d+)", topic)
    if m and f"Topic {m.group(1)}" in anchors:
        return anchors[f"Topic {m.group(1)}"]
    m = re.search(r"§(0\.\d+)", topic)
    return anchors.get(m.group(1), "") if m else ""


def collect():
    nodes, by_key = [], {}
    anchors = math_anchors()
    for track in TRACKS:
        for order, path in enumerate(sorted(glob.glob(f"{ROOT}/statsPy/{track}/*.py"))):
            base = os.path.basename(path)[:-3]
            txt = open(path, encoding="utf-8").read()
            key = base.split("_")[0]
            m = re.search(r"^#\s+#\s+(.+)$", txt, re.M)
            full = clean(m.group(1)) if m else base
            title = full.split(":", 1)[1].strip() if ":" in full else full
            mt = re.search(r"\*\*Curriculum link:\*\*\s*(.+)$", txt, re.M)
            topic = clean(mt.group(1)) if mt else ""
            topic = re.sub(r",?\s*equations.*$", "", topic).replace("stats.md -> ", "").strip()
            topic = re.sub(r"\s*\(Topic \d+\)$", "", topic)
            learn = learn_list(txt)
            deps = []
            # stop before "Reading order: step 24 of 74": those are not module numbers
            md = re.search(r"\*\*(?:Assumes|Core modules used):\*\*\s*(.+?)(?=\n#\s*\n|\*\*Reading order)", txt, re.S)
            if md:
                blob = re.sub(r"\n#\s?", " ", md.group(1)).replace("`", "")
                blob = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", blob)  # links to their text
                blob = re.sub(r"\([^)]*\)", " ", blob)          # drop glosses
                # 28a / 28b are module ids too, so the suffix must be allowed.
                deps = re.findall(r"\b([CF]\d|\d{2}[ab]?)\b", blob)
            nodes.append(dict(key=key, id=base, track=track, order=order, title=title,
                              topic=topic, learn=learn, math=math_link(topic, anchors),
                              _deps=deps))
            by_key[key] = base

    valid = _valid_keys()
    edges = []
    for n in nodes:
        for d in n.pop("_deps"):
            if (d in valid or re.match(r"^[EF]\d$", d)) and by_key.get(d, n["id"]) != n["id"]:
                edges.append({"from": by_key[d], "to": n["id"], "kind": "dep"})
    # Reading-order stages, for the contents list and the course map. The
    # order is a teaching decision stated once, in tools/build_crossref.py;
    # each case study sits in the stage whose topics it combines.
    key_to_id = {n["key"]: n["id"] for n in nodes}
    stages = []
    for name, keys, case_studies in READING_ORDER:
        ids = [key_to_id[k] for k in keys if k in key_to_id]
        ids += [key_to_id[k] for k in re.findall(r"\bC\d\b", case_studies) if k in key_to_id]
        stages.append({"name": name, "ids": ids})
    placed = {i for st in stages for i in st["ids"]}
    missing = sorted(set(key_to_id.values()) - placed)
    if missing:
        raise SystemExit(f"modules missing from READING_ORDER in build_crossref.py: {missing}")

    for n in nodes:                                            # escape once, here
        for f in ("title", "topic"):
            n[f] = html.escape(n[f], quote=False)
        n["learn"] = [html.escape(item, quote=False) for item in n["learn"]]
    return {"nodes": nodes, "edges": edges, "stages": stages}


def write(path):
    data = collect()
    tpl = open(f"{ROOT}/docs/_template.html", encoding="utf-8").read()
    out = tpl.replace("__DATA__", json.dumps(data, separators=(",", ":")))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    open(path, "w", encoding="utf-8").write(out)
    deps = sum(e["kind"] == "dep" for e in data["edges"])
    print(f"{os.path.relpath(path, ROOT)}: {len(data['nodes'])} modules, {deps} dependency edges")


def main():
    if "--check" in sys.argv:
        data = collect()
        missing = [n["key"] for n in data["nodes"] if not n["math"]]
        if missing:
            raise SystemExit(f"no topic page found for: {missing}")
        print(f"course map: {len(data['nodes'])} modules parse")
        return
    write(f"{ROOT}/html/index.html")


if __name__ == "__main__":
    main()
