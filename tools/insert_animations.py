#!/usr/bin/env python3
"""Put the equation animations into the course modules, next to the text that
first mentions each equation.

stats.md numbers its equations, (0.28), (7.4), ... and every one has a
walkthrough video in animations/rendered/equations/ (tools/build_animations.sh).
This script reads each rewritten module, collects the equations of the
module's own topic (Part 0 for the foundations, topic k for module k) that
each section's text cites for the first time, and ends that section, just
before the next heading, with a small cell that plays them:

    Python                                   R
    # %%                                     #+ watch_3
    # Watch the equations of this section    # Watch the equations of this section
    course.show_equations("0.27", "0.28")    course$show_equations("0.27", "0.28")

Each equation is shown once per module, never before the setup cell (which
loads `course`) and never in the problems. At the end of a section the video
is a recap and never comes between a paragraph and the code it describes. Running the script again first
removes the cells it made, so it is safe to rerun after editing a module.

    python3 tools/insert_animations.py          # update the modules
    python3 tools/insert_animations.py --check  # exit 1 if a module is out of date
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
EQUATIONS = {e["number"] for e in json.loads((ROOT / "animations" / "equations" / "equations.json").read_text())}
REFERENCE = re.compile(r"\((\d{1,2}\.\d{1,2}[a-z]?)\)")
NOTE = "# Watch the equations of this section move (videos in animations/rendered/equations/)."
OLD_NOTE = r"# Watch the equations [^\n]*"
TRACKS = ("foundations", "core", "bioinformatics")


def topic_of(path):
    """Part 0 for the foundations modules, the module number otherwise."""
    if path.name.startswith("F"):
        return "0"
    number = re.match(r"(\d+)_", path.name)
    return str(int(number.group(1))) if number else None


def wanted(text, topic, shown):
    """Equations of `topic` cited in `text` and not yet shown, in order."""
    found = []
    for number in REFERENCE.findall(text):
        if number in EQUATIONS and number.split(".")[0] == topic and number not in shown and number not in found:
            found.append(number)
    return found


def quoted(numbers):
    return ", ".join(f'"{n}"' for n in numbers)


def split_at_headings(cell):
    """A markdown cell whose `## ` heading comes after some text becomes two
    cells, so every section starts with its own cell."""
    if not cell.startswith("# %% [markdown]"):
        return [cell]
    lines = cell.split("\n")
    parts = [[lines[0]]]
    for line in lines[1:]:
        has_text = any(l.strip("# ").strip() for l in parts[-1][1:])
        if line.startswith("# ## ") and has_text:
            while parts[-1][-1].strip() in ("#", ""):
                parts[-1].pop()
            parts.append(["# %% [markdown]"])
        parts[-1].append(line)
    return ["\n".join(part) + ("\n\n" if k < len(parts) - 1 else "") for k, part in enumerate(parts)]


def update_python(text, topic):
    """Remove old animation cells, then end each section (before the next
    `## ` heading) with a cell playing the equations the section first cites."""
    text = re.sub(r"# %%\n" + OLD_NOTE + r"\ncourse\.show_equations\([^)]*\)\n\n*", "", text)
    cells = [part for cell in re.split(r"(?m)^(?=# %%)", text) for part in split_at_headings(cell)]
    out, shown, pending, active = [], set(), [], False

    def close_section():
        if active and pending:
            if not out[-1].endswith("\n\n"):
                out[-1] = out[-1].rstrip("\n") + "\n\n"
            out.append(f"# %%\n{NOTE}\ncourse.show_equations({quoted(pending)})\n\n")
            shown.update(pending)
        pending.clear()

    for cell in cells:
        is_markdown = cell.startswith("# %% [markdown]")
        if is_markdown and re.search(r"(?m)^# ## ", cell):
            close_section()                    # a new section starts here
            if re.search(r"(?m)^# ## .*[Pp]roblem", cell):
                active = False
        out.append(cell)
        if not is_markdown and re.search(r"(?m)^import course\b", cell):
            active = True                      # course is loaded from here on
        if active and is_markdown:
            pending.extend(wanted(cell, topic, shown | set(pending)))
    close_section()
    return "".join(out)


def update_r(text, topic):
    """The same for a knitr::spin R module (#' markdown, #+ chunk headers)."""
    text = re.sub(r"#\+ watch_\d+\n" + OLD_NOTE + r"\ncourse\$show_equations\([^)]*\)\n\n*", "", text)
    out, shown, pending, active, count = [], set(), [], False, 0

    def close_section():
        nonlocal count
        if active and pending:
            while out and out[-1] == "":
                out.pop()
            count += 1
            out.extend(["", f"#+ watch_{count}", NOTE, f"course$show_equations({quoted(pending)})", ""])
            shown.update(pending)
        pending.clear()

    for line in text.split("\n"):
        if line.startswith("#' ## "):
            close_section()
            if re.match(r"#' ## .*[Pp]roblem", line):
                active = False
        out.append(line)
        if active and line.startswith("#'"):
            pending.extend(wanted(line, topic, shown | set(pending)))
        if "course.R" in line and line.lstrip().startswith("source("):
            active = True
    close_section()
    return "\n".join(out)


def modules():
    """(path, updater) for every rewritten module in both languages."""
    for track in TRACKS:
        for path in sorted((ROOT / "statsPy" / track).glob("*.py")):
            if re.search(r"(?m)^import course\b", path.read_text(encoding="utf-8")) and topic_of(path):
                yield path, update_python
        for path in sorted((ROOT / "statsR" / track).glob("*.R")):
            if "course$setup(" in path.read_text(encoding="utf-8") and topic_of(path):
                yield path, update_r


def main():
    check = "--check" in sys.argv
    stale = []
    for path, updater in modules():
        old = path.read_text(encoding="utf-8")
        new = updater(old, topic_of(path))
        if new != old:
            stale.append(path.relative_to(ROOT))
            if not check:
                path.write_text(new, encoding="utf-8")
    if check:
        for path in stale:
            print(f"animation cells out of date: {path} (run python3 tools/insert_animations.py)")
        sys.exit(1 if stale else 0)
    print(f"{len(stale)} module(s) updated")


if __name__ == "__main__":
    main()
