#!/usr/bin/env python3
"""Collect every numbered equation of stats.md, with the meaning of its symbols.

Each equation in stats.md is written as

    $$ ...latex... \\tag{0.28}$$

    where $\\sigma$ is the standard deviation ... and $n$ the number of ...

This script reads every such equation, the topic it belongs to, and the
paragraph after it. From a paragraph that starts with "where", it pulls out
each symbol ($...$) and the words that explain it. The result,
animations/equations/equations.json, drives the equation walkthrough
animations (animations/scenes/equations.py): one short video per equation
that writes the equation and then points at each symbol with its meaning.

    python3 tools/extract_equations.py          # rewrite the JSON
    python3 tools/extract_equations.py --check  # exit 1 if it is out of date
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
STATS = ROOT / "stats.md"
OUT = ROOT / "animations" / "equations" / "equations.json"

EQUATION = re.compile(r"\$\$(.+?)\\tag\{([0-9A-Z]+\.[0-9]+[a-z]?)\}\s*\$\$", re.S)   # 0.28, 7.7a, B.3
HEADING = re.compile(r"^(#{1,3}) (.+)$", re.M)


def plain(text):
    """Markdown to plain words: drop links, bold, code ticks and footnotes."""
    text = re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"\[\^[^\]]+\]", "", text)
    text = text.replace("**", "").replace("`", "")
    text = re.sub(r"\s+", " ", text)
    return text.strip()


def clean_meaning(words):
    """Tidy the words after a symbol into a short meaning (may contain $math$)."""
    words = words.strip(" ,;:")
    words = re.sub(r"^(is|are|being|means)\s+", "", words)
    words = re.sub(r"\s+(and|or)$", "", words)
    words = re.sub(r"\*([^*]+)\*", r"\1", words)          # *italic* -> plain
    return words.strip(" ,;:")


def first_sentence(paragraph):
    """The paragraph up to the first full stop that is outside $...$ maths."""
    inside = False
    for i, ch in enumerate(paragraph):
        if ch == "$":
            inside = not inside
        elif ch == "." and not inside and (i + 1 == len(paragraph) or paragraph[i + 1] == " "):
            if i > 0 and paragraph[i - 1].isdigit() and i + 1 < len(paragraph) and paragraph[i + 1:i + 2].isdigit():
                continue
            return paragraph[:i]
    return paragraph


ITEM_START = re.compile(r"(?:^where\s+|,\s+(?:and\s+|or\s+)?|;\s+|\s+and\s+)\$")


def symbol_meanings(paragraph):
    """[(symbol latex, meaning), ...] from a 'where ...' paragraph.

    A new item starts at a $symbol$ that follows "where", a comma, a
    semicolon or "and"; anything up to the next item is that symbol's
    meaning (and may itself contain $maths$). "$a$ and $b$ the ..." gives
    the meaning to both symbols together.
    """
    if not paragraph.lower().startswith("where"):
        return []
    sentence = first_sentence(paragraph)
    starts = [m.end() - 1 for m in ITEM_START.finditer(sentence)]   # index of the opening $
    items = []
    for k, start in enumerate(starts):
        stop = starts[k + 1] if k + 1 < len(starts) else len(sentence)
        chunk = sentence[start:stop]
        close = chunk.find("$", 1)
        if close < 0:
            continue
        symbol = chunk[1:close].strip()
        meaning = clean_meaning(plain(chunk[close + 1:]))
        items.append([symbol, meaning])
    merged = []
    pending = []
    for symbol, meaning in items:
        if meaning in ("", "and", "or"):
            pending.append(symbol)
            continue
        if pending:
            symbol = ", ".join(pending + [symbol])
            pending = []
        merged.append((symbol, meaning[:120]))
    return merged[:7]


def topic_of(position, headings):
    current = ""
    for start, level, text in headings:
        if start > position:
            break
        if level <= 2:
            current = text
    return re.sub(r"\[([^\]]+)\]\([^)]*\)", r"\1", current)


def extract():
    text = STATS.read_text(encoding="utf-8")
    headings = [(m.start(), len(m.group(1)), m.group(2).strip()) for m in HEADING.finditer(text)]
    equations = []
    for match in EQUATION.finditer(text):
        latex = re.sub(r"\s+", " ", match.group(1)).strip()
        number = match.group(2)
        after = text[match.end():].lstrip("\n")
        paragraph = plain(after.split("\n\n")[0]) if not after.startswith("$$") else ""
        equations.append({
            "number": number,
            "name": "eq_" + number.replace(".", "_"),
            "topic": topic_of(match.start(), headings),
            "latex": latex,
            "explanation": paragraph[:400],
            "symbols": [{"latex": s, "meaning": w} for s, w in symbol_meanings(paragraph)],
        })
    return equations


def main():
    equations = extract()
    wanted = json.dumps(equations, indent=1, ensure_ascii=True) + "\n"
    if "--check" in sys.argv:
        current = OUT.read_text(encoding="utf-8") if OUT.exists() else ""
        if current != wanted:
            print("animations/equations/equations.json is stale: run python3 tools/extract_equations.py")
            sys.exit(1)
        return
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(wanted, encoding="utf-8")
    with_symbols = sum(1 for e in equations if e["symbols"])
    print(f"{len(equations)} equations ({with_symbols} with symbol meanings) -> {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
