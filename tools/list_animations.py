#!/usr/bin/env python3
"""Write animations/README.md: the index of every course animation.

One row per numbered equation of stats.md (its question and video file) and
one per concept animation. The questions come from
animations/scenes/visual_specs.py, so the index never drifts from the videos.

    python3 tools/list_animations.py          # rewrite the index
    python3 tools/list_animations.py --check  # exit 1 if it is out of date
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
ANIMATIONS = ROOT / "animations"
sys.path.insert(0, str(ANIMATIONS / "scenes"))
from visual_specs import SPECS  # noqa: E402  (plain data, no manimgx needed)

HEADER = """# Course animations

Short videos that show what an idea or an equation does, with moving shapes:
a mean as a balance point, a variance as the average area of squares, a
p-value as a shaded tail, PCA as a line spinning to the direction of most
spread, the lasso as a diamond touching an ellipse.

* `rendered/equations/eq_<number>.mp4`: one walkthrough per numbered equation
  of [stats.md](../stats.md). Each asks the question the equation answers,
  writes the equation, animates a picture whose shapes are coloured like the
  symbols they stand for, and ends on a one-line takeaway.
* `rendered/<name>.mp4`: concept animations.

The notebooks play them with `course.show_equations("0.28")` (Python) or
`course$show_equations("0.28")` (R); the videos stay here for reuse anywhere.

Make or remake them (inside the course's Python image, nothing installed on
your computer):

    tools/build_animations.sh                 # everything
    tools/build_animations.sh equations 7.1   # one equation
    tools/build_animations.sh sampling_distribution

The scene code is in `scenes/`: `equations.py` (the walkthrough frame),
`visuals*.py` (the pictures), `visual_specs.py` (which picture, question and
takeaway each equation gets), `course_style.py` (colours).
"""


def concept_rows():
    rows = []
    for path in sorted((ANIMATIONS / "scenes").glob("*.py")):
        if path.name in ("course_style.py", "equations.py", "visual_specs.py") or path.name.startswith("visuals"):
            continue
        doc = re.search(r'"""(.*?)"""', path.read_text(encoding="utf-8"), re.S)
        first = doc.group(1).strip().splitlines()[0] if doc else ""
        rows.append(f"| [{path.stem}](rendered/{path.stem}.mp4) | {first} |")
    return rows


def equation_rows():
    equations = json.loads((ANIMATIONS / "equations" / "equations.json").read_text(encoding="utf-8"))
    rows, topic = [], None
    for eq in equations:
        if eq["topic"] != topic:
            topic = eq["topic"]
            rows += ["", f"### {topic}", "", "| Eq. | Question | Video |", "|---|---|---|"]
        question = SPECS.get(eq["number"], {}).get("question", "")
        name = "eq_" + eq["number"].replace(".", "_")
        rows.append(f"| ({eq['number']}) | {question} | [{name}.mp4](rendered/equations/{name}.mp4) |")
    return rows


def build():
    lines = [HEADER, "## Concept animations", "", "| Video | What it shows |", "|---|---|", *concept_rows(), "",
             "## Equation walkthroughs", *equation_rows(), ""]
    return "\n".join(lines)


def main():
    text = build()
    target = ANIMATIONS / "README.md"
    if "--check" in sys.argv:
        if not target.exists() or target.read_text(encoding="utf-8") != text:
            print("animations/README.md is out of date: run python3 tools/list_animations.py")
            sys.exit(1)
        return
    target.write_text(text, encoding="utf-8")
    print(f"wrote {target.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
