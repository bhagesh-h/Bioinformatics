#!/usr/bin/env python3
"""Keep the topic pages, the modules, the guide tables and the README in step.

A module's number IS its topic number, so
the concordance is mostly mechanical. What is NOT mechanical, and what this
tool exists to keep honest, is:

  * the handful of topics served by more than one module (28a/28b), and the
    one module serving more than one topic (34);
  * the READING ORDER, which is no longer the same as the numeric order -
    the applied modules are numbered 20-30 but are read after the core ones;
  * the foundations and case-study tracks, which are not numbered by topic;
  * the Next link of every module, which follows the reading order, and the
    rule that no module assumes one that comes later.

Every table it writes is delimited by markers, so the surrounding prose is
edited by hand and the tables are never edited by hand:

    <!-- BEGIN crossref:NAME -->   ... generated ...   <!-- END crossref:NAME -->

It also writes the Notebook line and the previous/next links of every topic
page (docs/topics/), and the topic and term lists in README.md.

Run after adding or renaming a module or a page.  `tools/check_docs.py` verifies the
committed files match what this would generate.
"""
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Reading order is a teaching decision, not a numeric fact.  Stated once, here.
READING_ORDER = [
    ("Absolute basics", ["F1", "F2", "F3", "F4", "F5", "F6", "F7"], "-"),
    ("Foundations", ["00", "01", "02", "03", "04", "05", "06", "07", "08", "47", "09"], "-"),
    ("Models", ["10", "11", "12", "13", "48", "14", "49", "50", "15"], "-"),
    ("High-dimensional", ["16", "17", "18", "51", "19"], "`C1` design audit"),
    ("Inference and validation", ["28a", "31", "52", "32", "33", "34"],
     "`C3` prediction audit, `C4` causal question"),
    ("Modern core methods", ["36", "37", "38", "55", "39", "40"], "-"),
    ("Applied assays", ["20", "21", "22", "23", "58", "24", "53", "28b", "54", "59", "57", "25", "26", "60", "61", "27",
                        "29", "30"], "`C2` RNA-seq end to end"),
    ("Advanced applied", ["41", "42", "43", "56", "44", "45", "46"],
     "`C5` real data, real problems"),
]


TOPICS = os.path.join(ROOT, "docs", "topics")
TERMS = os.path.join(ROOT, "docs", "terms")


def page_title(path):
    with open(path, encoding="utf-8") as f:
        return f.readline().lstrip("# ").strip()


def topic_pages():
    """Every topic page: file name -> title, in a stable order."""
    return {fn: page_title(os.path.join(TOPICS, fn)) for fn in sorted(os.listdir(TOPICS)) if fn.endswith(".md")}


def topics_from_pages():
    """topic number -> (title, file name)."""
    out = {}
    for fn, title in topic_pages().items():
        m = re.match(r"Topic (\d+): (.+)", title)
        if m:
            out[int(m.group(1))] = (m.group(2).strip(), fn)
    return out


def basics_pages():
    """Part 0 section number -> file name."""
    out = {}
    for fn, title in topic_pages().items():
        m = re.match(r"0\.(\d+) ", title)
        if m:
            out[int(m.group(1))] = fn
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
            m = re.search(r"Curriculum link:\*{0,2}\s*(?:`?stats\.md`?\s*->\s*)?(.+)", txt)
            spec = m.group(1).strip() if m else ""
            head = re.sub(r"\(\d+\.\d+\)", "", spec.split("equation")[0])
            topics = [int(x) for x in re.findall(r"\b(\d+)\b", head)]
            m = re.search(r"^#+ #+ (?:Module|Applied|Case study|Exercise|Foundations?)[^:]*:\s*(.+)",
                          txt, re.M)
            title = m.group(1).strip() if m else stem
            sections = re.findall(r"§[\d.]+(?:\s*-\s*§[\d.]+)?", spec)
            covered = []
            for sec in sections:
                nums = [int(x) for x in re.findall(r"§0\.(\d+)", sec)]
                covered += list(range(nums[0], nums[-1] + 1))
            out[mid] = dict(slug=stem, dir=sub, topics=topics, title=title,
                            sections=", ".join(sections), basics=covered)
    return out


def by_topic(mods):
    out = {}
    for mid, m in mods.items():
        if m["dir"] in ("foundations", "case_studies"):
            continue
        for t in m["topics"]:
            out.setdefault(t, []).append(mid)
    return out


def table_concordance(tops, mods):
    rows = ["| Topic | Title | Module (add `statsPy/`+`.py` or `statsR/`+`.R`) |",
            "|---|---|---|"]
    serving = by_topic(mods)
    for t in sorted(tops):
        title, fn = tops[t]
        ids = sorted(serving.get(t, []))
        cell = "<br>".join(f"`{mods[i]['dir']}/{mods[i]['slug']}`" for i in ids) or "-"
        rows.append(f"| {t} | [{title}](../topics/{fn}) | {cell} |")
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


def page_modules(tops, mods):
    """topic page file name -> module ids that run it, in reading order."""
    order = {k: i for i, k in enumerate(reading_sequence(mods))}
    serving = by_topic(mods)
    out = {}
    for t, (_, fn) in tops.items():
        out[fn] = sorted(serving.get(t, []), key=lambda k: order.get(k, 999))
    for n, fn in basics_pages().items():
        out[fn] = [k for k, m in mods.items() if n in m["basics"]]
    return out


def page_order(tops, mods):
    """Topic pages in reading order: Part 0, then topics by their first module, then appendices."""
    pages = [basics_pages()[n] for n in sorted(basics_pages())]
    seen = set(pages)
    serving = page_modules(tops, mods)
    first = {}
    for fn, ids in serving.items():
        for k in ids:
            if k != "00":
                first.setdefault(fn, reading_sequence(mods).index(k))
    for fn in sorted(first, key=first.get):
        if fn not in seen:
            pages.append(fn); seen.add(fn)
    rest = [fn for fn in topic_pages() if fn not in seen]
    return pages + sorted(rest, key=lambda f: (not f.startswith("topic-"), f))


def notebook_line(ids, mods):
    order = reading_sequence(mods)
    parts = []
    for k in ids:
        m = mods[k]
        py = f"../../statsPy/notebooks/{m['dir']}/{m['slug']}.ipynb"
        r = f"../../statsR/notebooks/{m['dir']}/{m['slug']}.Rmd"
        step = f", step {order.index(k) + 1} of {len(order)}" if k in order else ""
        parts.append(f"`{k}` [Python]({py}) | [R]({r}){step}")
    return ("**Notebook:** " + "; ".join(parts) +
            " in the [reading order](../guide/reading-order.md).")


def rewrite_topic_pages(tops, mods):
    """The Notebook line under each page title and the previous/next links at the end."""
    serving = page_modules(tops, mods)
    order = page_order(tops, mods)
    titles = topic_pages()
    touched = []
    for i, fn in enumerate(order):
        path = os.path.join(TOPICS, fn)
        src = open(path, encoding="utf-8").read()
        lines = src.split("\n")
        lines = [l for l in lines if not l.startswith(("**Notebook:**", "**Module:**"))]
        while len(lines) > 1 and lines[1] == "" and len(lines) > 2 and lines[2] == "":
            del lines[1]
        if serving.get(fn):
            lines[1:1] = ["", notebook_line(serving[fn], mods)]
        text = "\n".join(lines)
        nav = []
        if i > 0:
            nav.append(f"Previous: [{titles[order[i - 1]]}]({order[i - 1]})")
        if i + 1 < len(order):
            nav.append(f"Next: [{titles[order[i + 1]]}]({order[i + 1]})")
        nav.append("[All topics](../../README.md#topics)")
        body = "<!-- BEGIN crossref:nav -->\n---\n\n" + " | ".join(nav) + "\n<!-- END crossref:nav -->"
        if "<!-- BEGIN crossref:nav -->" in text:
            text = re.sub(r"<!-- BEGIN crossref:nav -->.*?<!-- END crossref:nav -->", body, text, flags=re.S)
        else:
            text = text.rstrip() + "\n\n" + body + "\n"
        if text != src:
            open(path, "w", encoding="utf-8").write(text)
            touched.append(fn)
    return touched


def readme_topics(tops, mods):
    """The topic pages, grouped by reading stage, as a list of titles."""
    serving = page_modules(tops, mods)
    titles = topic_pages()
    placed, out = set(), []
    for n, (stage, keys, extra) in enumerate(READING_ORDER, start=1):
        pages = []
        if n == 1:
            pages = [basics_pages()[k] for k in sorted(basics_pages())]
        for k in keys:
            if k == "00":
                continue
            for fn, ids in serving.items():
                if k in ids and fn not in placed and fn not in pages and fn.startswith("topic-"):
                    pages.append(fn)
        placed.update(pages)
        out.append(f"**{n}. {stage}**\n")
        out += [f"- [{titles[fn]}](docs/topics/{fn})" for fn in pages]
        out.append("")
    rest = [fn for fn in titles if fn not in placed]
    out.append("**Reference**\n")
    out += ["- [Notation](docs/guide/notation.md)", "- [Module map](docs/guide/module-map.md)"]
    out += [f"- [{titles[fn]}](docs/topics/{fn})" for fn in sorted(rest)]
    out.append("- [References](docs/guide/references.md)")
    return "\n".join(out)


def readme_terms():
    """Every term page, A to Z, one collapsible block per letter."""
    terms = sorted(((page_title(os.path.join(TERMS, fn)), fn) for fn in os.listdir(TERMS) if fn.endswith(".md")),
                   key=lambda t: t[0].lower())
    out, letters = [], {}
    for title, fn in terms:
        letters.setdefault(title[0].upper() if title[0].isalpha() else "#", []).append((title, fn))
    for letter in sorted(letters):
        out.append(f"<details><summary><b>{letter}</b></summary>\n")
        out += [f"- [{t}](docs/terms/{fn})" for t, fn in letters[letter]]
        out.append("\n</details>")
    return "\n".join(out)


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
    (Python and R), right after the Assumes paragraph."""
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
            else:                       # the Assumes text can run over several lines
                while lines[at + 1].strip() != marker.strip() and not lines[at + 1].startswith(marker + "**"):
                    at += 1
            lines.insert(at + 1, line)
            new = "\n".join(lines)
            if new != open(path, encoding="utf-8").read():
                open(path, "w", encoding="utf-8").write(new)
                touched.append(os.path.relpath(path, ROOT))
    return touched


def write_plan_hours(mods):
    """Fill the Hours column and the totals of the weekly plan from the module
    times. Returns (changed, problems)."""
    path = os.path.join(ROOT, "docs/guide/weekly-plan.md")
    old = open(path, encoding="utf-8").read()
    time = {k: minutes(os.path.join(ROOT, "statsPy", m["dir"], m["slug"] + ".py")) for k, m in mods.items()}
    listed, problems, weeks = [], [], 0

    def fix(match):
        nonlocal weeks
        weeks += 1
        keys = [k.strip() for k in match.group(2).split(",")]
        listed.extend(keys)
        hours = round(sum(time.get(k, 0) for k in keys) / 30) / 2
        if hours > 6:
            problems.append(f"week {match.group(1)} takes {hours:g} hours")
        return f"| {match.group(1)} | {match.group(2)} | {hours:g} |"
    new = re.sub(r"^\| (\d+) \| ([^|]+?) \| [\d.]+ \|", fix, old, flags=re.M)
    if listed != reading_sequence(mods):
        problems.append("the weekly plan does not follow the reading order")
    total = round(sum(time.values()) / 60)
    new = re.sub(r"The \d+ notebooks take about \d+ hours in total: \d+ weeks",
                 f"The {len(mods)} notebooks take about {total} hours in total: {weeks} weeks", new)
    if new != old:
        open(path, "w", encoding="utf-8").write(new)
    return new != old, problems


LABEL = {"foundations": "", "core": "Module ", "bioinformatics": "Applied ", "case_studies": "Case study "}


def write_next_lines(mods):
    """Point every '**Next:**' link at the module that follows in READING_ORDER.
    A link that is already right keeps its hand-written label."""
    order = reading_sequence(mods)
    touched = []
    for mid, after in zip(order, order[1:]):
        m, t = mods[mid], mods[after]
        up = "" if m["dir"] == t["dir"] else f"../{t['dir']}/"
        for lang, ext, view in (("statsPy", ".py", ".ipynb"), ("statsR", ".R", ".nb.html")):
            path = os.path.join(ROOT, lang, m["dir"], m["slug"] + ext)
            if not os.path.exists(path):
                continue
            src = open(path, encoding="utf-8").read()
            target = f"{up}{t['slug']}{view}"

            def fix(match):
                if f"]({target})" in match.group(0):
                    return match.group(0)
                return f"{match.group(1)}**Next:** [{LABEL[t['dir']]}{after} {t['title']}]({target})."
            new = re.sub(r"^(#'? )\*\*Next:\*\* .*$", fix, src, flags=re.M)
            if new != src:
                open(path, "w", encoding="utf-8").write(new)
                touched.append(os.path.relpath(path, ROOT))
    return touched


def too_early(mods):
    """Modules that say they need a module that comes later in READING_ORDER."""
    order = reading_sequence(mods)
    bad = []
    for k, mid in enumerate(order):
        m = mods[mid]
        txt = open(os.path.join(ROOT, "statsPy", m["dir"], m["slug"] + ".py"), encoding="utf-8").read()
        # the paragraph may run over several lines; it ends at an empty "#" line
        para = re.search(r"\*\*Assumes:\*\*(.*?)\n#\s*\n", txt, re.S)
        used = re.search(r"\*\*Core modules used:\*\*(.*)", txt)       # case studies
        needs = re.findall(r"`(\w+)`", para.group(1)) if para else []
        needs += re.findall(r"\b(\d\d[ab]?)\b", used.group(1)) if used else []
        for need in needs:
            if need in order and order.index(need) > k:
                bad.append(f"{mid} assumes {need}, which comes later")
    return bad


def facts(tops, mods):
    """One table of counts, so documents never state stale numbers."""
    tracks = {}
    for m in mods.values():
        tracks[m["dir"]] = tracks.get(m["dir"], 0) + 1
    tags = sum(len(re.findall(r"\\tag\{", open(os.path.join(TOPICS, fn), encoding="utf-8").read()))
               for fn in topic_pages())
    terms = [f for f in os.listdir(TERMS) if f.endswith(".md")]
    library = [f for f in os.listdir(os.path.join(ROOT, "statsPy", "biostat")) if f.endswith(".py") and f != "__init__.py"]
    rows = ["| What | Count |", "|---|---|",
            f"| foundation notebooks | {tracks.get('foundations', 0)} |",
            f"| core modules | {tracks.get('core', 0)} |",
            f"| applied (bioinformatics) modules | {tracks.get('bioinformatics', 0)} |",
            f"| case studies | {tracks.get('case_studies', 0)} |",
            f"| notebooks in each language | {len(mods)} |",
            f"| topic pages (Part 0, Topics 1-{max(tops)}, appendices) | {len(topic_pages())} |",
            f"| numbered equations | {tags} |",
            f"| term pages | {len(terms)} |",
            f"| course library files per language | {len(library)} |"]
    return "\n".join(rows)


def main():
    tops, mods = topics_from_pages(), modules()
    blocks = {
        "concordance": table_concordance(tops, mods),
        "reading-order": table_reading_order(mods),
        "foundations": table_track(mods, "foundations",
                                  "| # | Module | Covers |"),
        "case-studies": table_track(mods, "case_studies",
                                    "| # | Case study | Topics combined |"),
        "facts": facts(tops, mods),
        "readme-topics": readme_topics(tops, mods),
        "readme-terms": readme_terms(),
    }
    touched = []
    pages = rewrite_topic_pages(tops, mods)
    if pages:
        touched.append(f"notebook and nav lines in {len(pages)} topic pages")
    reading = write_reading_lines(mods)
    if reading:
        touched.append(f"reading-order lines in {len(reading)} module files")
    links = write_next_lines(mods)
    if links:
        touched.append(f"Next links in {len(links)} module files")
    plan, plan_problems = write_plan_hours(mods)
    if plan:
        touched.append("hours in the weekly plan")
    for path in ("README.md", "docs/guide/module-map.md", "docs/guide/reading-order.md",
                 "docs/guide/whats-in-the-course.md"):
        for name, body in blocks.items():
            if splice(path, name, body):
                touched.append(f"{path}:{name}")
    print(f"crossref: {len(tops)} topics, {len(mods)} modules")
    early = too_early(mods)
    if early:
        print("  WRONG ORDER: " + "; ".join(early))
        return 1
    if plan_problems:
        print("  PLAN: " + "; ".join(plan_problems))
    print("  updated: " + (", ".join(touched) if touched else "nothing (in sync)"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
