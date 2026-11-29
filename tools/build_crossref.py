#!/usr/bin/env python3
"""Generate the stats.md <-> module concordance, in both directions.

Since the renumbering, a module's number IS its `stats.md` topic number, so
the concordance is mostly mechanical. What is NOT mechanical, and what this
tool exists to keep honest, is:

  * the handful of topics served by more than one module (28a/28b), and the
    one module serving more than one topic (34);
  * the READING ORDER, which is no longer the same as the numeric order -
    the applied modules are numbered 20-30 but are read after the core ones;
  * the foundations and case-study tracks, which are not numbered by topic.

Every table it writes is delimited by markers, so the surrounding prose is
edited by hand and the tables are never edited by hand:

    <!-- BEGIN crossref:NAME -->   ... generated ...   <!-- END crossref:NAME -->

Run after adding or renaming a module.  `tools/check_docs.py` verifies the
committed files match what this would generate.
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Reading order is a teaching decision, not a numeric fact.  Stated once, here.
READING_ORDER = [
    ("Absolute basics", ["F1", "F2", "F3", "F4", "F5", "F6", "F7"], "-"),
    ("Foundations", ["00", "01", "02", "03", "04", "05", "06", "07", "47", "08", "09"],
     "`C1` design audit"),
    ("Models", ["10", "11", "12", "13", "48", "49", "14", "50", "15"], "-"),
    ("High-dimensional", ["16", "17", "18", "51", "19"], "-"),
    ("Inference and validation", ["28a", "31", "52", "32", "33", "34"],
     "`C3` prediction audit, `C4` causal question"),
    ("Modern core methods", ["36", "37", "55", "38", "39", "40"], "-"),
    ("Applied assays", ["20", "21", "22", "23", "24", "53", "54", "57", "25", "26", "27", "28b",
                        "29", "30"], "`C2` RNA-seq end to end"),
    ("Advanced applied", ["41", "42", "43", "56", "44", "45", "46"],
     "`C5` real data, real problems"),
]


def topics_from_stats_md():
    """topic number -> (title, part)."""
    out, part = {}, ""
    for line in open(os.path.join(ROOT, "stats.md")):
        m = re.match(r"^# (Part [^:]+):", line)
        if m:
            part = m.group(1)
        m = re.match(r"^## Topic (\d+): (.+)", line)
        if m:
            out[int(m.group(1))] = (m.group(2).strip(), part)
    return out


def modules():
    """module id -> dict(slug, dir, topics, title)."""
    out = {}
    for sub in ("foundations", "core", "bioinformatics", "case_studies"):
        d = os.path.join(ROOT, "statsPy", sub)
        if not os.path.isdir(d):
            continue
        for fn in sorted(os.listdir(d)):
            if not fn.endswith(".py"):
                continue
            stem = fn[:-3]
            txt = open(os.path.join(d, fn)).read()
            mid = stem.split("_")[0]
            m = re.search(r"Curriculum link:\*{0,2}\s*`?stats\.md`?\s*->\s*(.+)", txt)
            spec = m.group(1).strip() if m else ""
            head = re.sub(r"\(\d+\.\d+\)", "", spec.split("equation")[0])
            topics = [int(x) for x in re.findall(r"\b(\d+)\b", head)]
            m = re.search(r"^#+ #+ (?:Module|Applied|Case study|Exercise|Foundations?)[^:]*:\s*(.+)",
                          txt, re.M)
            title = m.group(1).strip() if m else stem
            sections = re.findall(r"§[\d.]+(?:\s*-\s*§[\d.]+)?", spec)
            out[mid] = dict(slug=stem, dir=sub, topics=topics, title=title,
                            sections=", ".join(sections))
    return out


def table_concordance(tops, mods):
    rows = ["| `stats.md` topic | Title | Module (add `statsPy/`+`.py` or `statsR/`+`.R`) |",
            "|---|---|---|"]
    by_topic = {}
    for mid, m in mods.items():
        if m["dir"] in ("foundations", "case_studies"):
            continue
        for t in m["topics"]:
            by_topic.setdefault(t, []).append(mid)
    for t in sorted(tops):
        title, _ = tops[t]
        ids = sorted(by_topic.get(t, []))
        if not ids:
            cell = "-"
        else:
            cell = "<br>".join(f"`{mods[i]['dir']}/{mods[i]['slug']}`" for i in ids)
        rows.append(f"| {t} | {title} | {cell} |")
    return "\n".join(rows)


def table_reading_order(mods):
    rows = ["| Stage | Modules, in order | Case study |", "|---|---|---|"]
    for stage, ids, ex in READING_ORDER:
        cells = []
        for i in ids:
            m = mods.get(i)
            cells.append(f"`{i}`" if m else f"`{i}`")
        rows.append(f"| {stage} | {' '.join(cells)} | {ex} |")
    return "\n".join(rows)


def table_track(mods, sub, header):
    rows = [header, "|---|---|---|"]
    for mid in sorted(mods, key=lambda k: (mods[k]["dir"] != sub, k)):
        m = mods[mid]
        if m["dir"] != sub:
            continue
        if sub == "foundations":
            tcell = m["sections"] or "Part 0"
        elif sub == "case_studies":
            tcell = ", ".join(str(t) for t in m["topics"])
        else:
            tcell = ", ".join(str(t) for t in m["topics"]) or "-"
        rows.append(f"| `{mid}` | `{m['slug']}` | {tcell} |")
    return "\n".join(rows)



def splice(path, name, body):
    p = os.path.join(ROOT, path)
    src = open(p).read()
    b, e = f"<!-- BEGIN crossref:{name} -->", f"<!-- END crossref:{name} -->"
    if b not in src:
        return False
    pat = re.compile(re.escape(b) + r".*?" + re.escape(e), re.S)
    new = pat.sub(f"{b}\n{body}\n{e}", src)
    if new != src:
        open(p, "w").write(new)
        return True
    return False


def rewrite_topic_module_lines(tops, mods):
    """Make every topic's **Module:** line name the real file(s), with the
    directory, so a reader can open it without consulting a table."""
    by_topic = {}
    for mid, m in mods.items():
        if m["dir"] in ("foundations", "case_studies"):
            continue
        for t in m["topics"]:
            by_topic.setdefault(t, []).append(mid)
    p = os.path.join(ROOT, "stats.md")
    src = open(p).read()
    cur = {"t": None}

    def line_sub(m):
        t = cur["t"]
        ids = sorted(by_topic.get(t, []))
        if not ids:
            return m.group(0)
        return "**Module:** " + ", ".join(
            f"`{mods[i]['dir']}/{mods[i]['slug']}`" for i in ids)

    out = []
    for line in src.split("\n"):
        mt = re.match(r"^## Topic (\d+):", line)
        if mt:
            cur["t"] = int(mt.group(1))
        if line.startswith("**Module:**") and cur["t"] is not None:
            line = line_sub(re.match(r"(.*)", line))
        out.append(line)
    new = "\n".join(out)
    if new != src:
        open(p, "w").write(new)
        return True
    return False


def reading_sequence(mods):
    """Every module and case study in reading order."""
    order = []
    for _, keys, extra in READING_ORDER:
        order += [k for k in keys if k in mods]
        order += [k for k in re.findall(r"\b(C\d)\b", extra) if k in mods]
    return order


def minutes(path):
    """Rough study time: reading the text plus working through the code."""
    words = code = 0
    for line in open(path, encoding="utf-8"):
        if line.startswith("# ") or line.startswith("#'"):
            words += len(line.split())
        elif line.strip() and not line.startswith("#"):
            code += 1
    raw = words / 110 + code * 0.35
    return max(30, int(15 * round(raw / 15)))


def write_reading_lines(mods):
    """Put 'Reading order: step k of N, about T minutes' in every module header
    (Python and R), right after the Assumes line."""
    order = reading_sequence(mods)
    touched = []
    for k, mid in enumerate(order, start=1):
        m = mods[mid]
        py = os.path.join(ROOT, "statsPy", m["dir"], m["slug"] + ".py")
        time = minutes(py)
        for path, marker in ((py, "# "), (os.path.join(ROOT, "statsR", m["dir"], m["slug"] + ".R"), "#' ")):
            if not os.path.exists(path):
                continue
            lines = open(path, encoding="utf-8").read().split("\n")
            line = f"{marker}**Reading order:** step {k} of {len(order)}, about {time} minutes."
            lines = [l for l in lines if not l.startswith(marker + "**Reading order:**")]
            at = next((i for i, l in enumerate(lines) if l.startswith(marker + "**Assumes:**")), None)
            if at is None:
                at = next(i for i, l in enumerate(lines) if l.startswith(marker + "**Next:**")) - 1
            lines.insert(at + 1, line)
            new = "\n".join(lines)
            if new != open(path, encoding="utf-8").read():
                open(path, "w", encoding="utf-8").write(new)
                touched.append(os.path.relpath(path, ROOT))
    return touched


def facts(tops, mods):
    """One table of counts, so documents never state stale numbers."""
    tracks = {}
    for m in mods.values():
        tracks[m["dir"]] = tracks.get(m["dir"], 0) + 1
    stats_md = open(os.path.join(ROOT, "stats.md"), encoding="utf-8").read()
    glossary = open(os.path.join(ROOT, "glossary.md"), encoding="utf-8").read()
    library = [f for f in os.listdir(os.path.join(ROOT, "statsPy", "biostat")) if f.endswith(".py") and f != "__init__.py"]
    rows = ["| What | Count |", "|---|---|",
            f"| foundation notebooks | {tracks.get('foundations', 0)} |",
            f"| core modules | {tracks.get('core', 0)} |",
            f"| applied (bioinformatics) modules | {tracks.get('bioinformatics', 0)} |",
            f"| case studies | {tracks.get('case_studies', 0)} |",
            f"| notebooks in each language | {len(mods)} |",
            f"| topics in stats.md | {len(tops)} |",
            f"| numbered equations in stats.md | {len(re.findall(r'\\tag\{', stats_md))} |",
            f"| glossary entries | {len(re.findall(r'^### ', glossary, re.M))} |",
            f"| course library files per language | {len(library)} |"]
    return "\n".join(rows)


def main():
    tops, mods = topics_from_stats_md(), modules()
    blocks = {
        "concordance": table_concordance(tops, mods),
        "reading-order": table_reading_order(mods),
        "foundations": table_track(mods, "foundations",
                                  "| # | Module | Covers |"),
        "case-studies": table_track(mods, "case_studies",
                                    "| # | Case study | Topics combined |"),
        "facts": facts(tops, mods),
    }
    touched = []
    if rewrite_topic_module_lines(tops, mods):
        touched.append("stats.md:**Module:** lines")
    reading = write_reading_lines(mods)
    if reading:
        touched.append(f"reading-order lines in {len(reading)} module files")
    for path in ("stats.md", "docs/GUIDE.md"):
        for name, body in blocks.items():
            if splice(path, name, body):
                touched.append(f"{path}:{name}")
    print(f"crossref: {len(tops)} topics, {len(mods)} modules")
    print("  updated: " + (", ".join(touched) if touched else "nothing (in sync)"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
