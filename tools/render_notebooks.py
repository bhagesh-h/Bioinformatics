#!/usr/bin/env python3
"""Turn the notebooks into plain page bodies for the web site.

tools/build_html.py runs this inside the course Python image (it needs
nbconvert and pygments):

    python3 tools/render_notebooks.py python OUT    # from the .ipynb notebooks
    python3 tools/render_notebooks.py r OUT         # from the .nb.html notebooks

For each notebook it writes OUT/<track>/<module>.html (the body, without the
page around it) and OUT/<track>/<module>/1.png, 2.png, ... (the figures). Both
languages get the same HTML, so one style sheet serves both:

    <div class="code">      the code of a cell, highlighted
    <pre class="out">       printed text
    <div class="table-wrap"><table>
    <img class="fig">       a figure
"""
import base64
import html
import json
import multiprocessing
import pathlib
import re
import struct
import sys

from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import get_lexer_by_name

ROOT = pathlib.Path(__file__).resolve().parent.parent
FORMAT = HtmlFormatter(nowrap=True)


def code_block(code, lang):
    shown = highlight(code.strip("\n"), get_lexer_by_name(lang), FORMAT).rstrip("\n")
    return f'<div class="code"><pre>{shown}</pre></div>\n'


STRING = r"""f?(["'])((?:(?!\1).)+)\1"""
LABELS = {"title": r"(?:set_title\(|suptitle\(|\btitle\s*=\s*|\bmain\s*=\s*|::title\()\s*(?:main\s*=\s*)?",
          "across": r"(?:set_xlabel\(|\bxlabel\s*=\s*|\bxlab\s*=\s*)\s*",
          "up": r"(?:set_ylabel\(|\bylabel\s*=\s*|\bylab\s*=\s*)\s*"}
SAVED_AS = r"""(?:course\.show\(|course\$show_plot\()\s*(?:\w+\s*,\s*)?["'](\w+)["']"""


def describe_figure(code):
    """Words for a figure, for readers who cannot see it: its own title and axis labels.

    The text below each figure ("What you see") says what it shows."""
    found = {}
    for part, before in LABELS.items():
        texts = [m[1] for m in re.findall(before + STRING, code)]
        texts = [re.sub(r"\s*[=:(,]?\s*(?:\{[^}]*\}|%[.\d]*[a-z]%?)\)?", "", t) for t in texts]   # numbers filled in later
        texts = [re.sub(r"\s+", " ", t.replace("\\n", " ").replace("$", "")).strip(" .,;:") for t in texts]
        found[part] = list(dict.fromkeys(t for t in texts if len(t) > 1))
    names = re.findall(SAVED_AS, code)
    title = "; ".join(found["title"])
    # without a title: the name it is saved under, and (add_sections) the section it is in
    words = [f"Figure: {title}." if title else f"Figure @@: {names[-1].replace('_', ' ') if names else 'plot'}."]
    for part, label in (("across", "Horizontal axis"), ("up", "Vertical axis")):
        if found[part]:
            words.append(f"{label}: {'; '.join(found[part])}.")
    return " ".join(words)


def figure(data, page, count, code):
    """Save one PNG next to the page and return its <img> tag."""
    raw = base64.b64decode(data)
    folder = page.with_suffix("")
    folder.mkdir(parents=True, exist_ok=True)
    (folder / f"{count}.png").write_bytes(raw)
    width, height = struct.unpack(">II", raw[16:24])        # from the PNG header
    return (f'<p><img class="fig" src="{page.stem}/{count}.png" width="{width}" height="{height}" '
            f'loading="lazy" alt="{html.escape(describe_figure(code))}"></p>\n')


def clean_table(table):
    """A pandas or knitr table without its own styling."""
    table = re.sub(r"<style.*?</style>", "", table, flags=re.S)
    table = re.sub(r"<colgroup>.*?</colgroup>", "", table, flags=re.S)
    table = re.sub(r'\s(?:border|class|style)="[^"]*"', "", table)
    return re.sub(r"</?div[^>]*>", "", table).strip()


def wrap_tables(body):
    return re.sub(r"<table>.*?</table>", lambda m: f'<div class="table-wrap">{m.group(0)}</div>', body, flags=re.S)


def python_body(source, page):
    from nbconvert.filters import markdown2html
    out, figures = [], 0
    for cell in json.loads(source.read_text(encoding="utf-8"))["cells"]:
        text = "".join(cell["source"])
        if cell["cell_type"] == "markdown":
            body = markdown2html(text)
            out.append(re.sub(r'<a class="anchor-link"[^>]*>.*?</a>', "", body))
            continue
        if cell["cell_type"] != "code":
            continue
        out.append(code_block(text, "python"))
        for o in cell.get("outputs", []):
            data = o.get("data", {})
            if "image/png" in data:
                figures += 1
                out.append(figure("".join(data["image/png"]), page, figures, text))
            elif "text/html" in data:
                out.append(clean_table("".join(data["text/html"])) + "\n")
            else:
                printed = "".join(o.get("text", data.get("text/plain", "")))
                if printed.strip():
                    out.append(f'<pre class="out">{html.escape(printed.rstrip(), quote=False)}</pre>\n')
    return "".join(out)


def r_body(source, page):
    text = source.read_text(encoding="utf-8")
    body = text[text.index("<!-- rnb-text-begin -->"):text.index('<div id="rmd-source-code">')]
    body = re.sub(r"<!--.*?-->", "", body, flags=re.S)
    body = re.sub(r'<pre class="r"><code>(.*?)</code></pre>',
                  lambda m: code_block(html.unescape(m.group(1)), "r"), body, flags=re.S)
    body = re.sub(r"<pre><code>(.*?)</code></pre>",
                  lambda m: f'<pre class="out">{m.group(1).rstrip()}</pre>', body, flags=re.S)
    pieces = re.split(r'<p>\s*<img src="data:image/png;base64,([^"]+)"[^>]*>\s*</p>', body)
    body = pieces[0]
    for count, (data, after) in enumerate(zip(pieces[1::2], pieces[2::2]), start=1):
        code = re.findall(r'<div class="code"><pre>(.*?)</pre></div>', body, flags=re.S)[-1]
        body += figure(data, page, count, html.unescape(re.sub(r"<[^>]+>", "", code))) + after
    body = unwrap_sections(body)
    return re.sub(r"<table.*?</table>", lambda m: clean_table(m.group(0)), body, flags=re.S)


def unwrap_sections(body):
    """Drop pandoc's section <div>s, keep the code <div>s."""
    out, stack = [], []
    for piece in re.split(r"(<div[^>]*>|</div>)", body):
        if piece.startswith("<div"):
            keep = 'class="code"' in piece
            stack.append(keep)
            if keep:
                out.append(piece)
        elif piece == "</div>":
            if stack and stack.pop():
                out.append(piece)
        else:
            out.append(piece)
    return "".join(out)


def add_sections(body):
    """Name the section in the description of every figure that has no title."""
    out, section = [], ""
    for piece in re.split(r"(<h[1-3]\b[^>]*>.*?</h[1-3]>)", body, flags=re.S):
        if re.match(r"<h[1-3]\b", piece):
            section = html.unescape(re.sub(r"<[^>]+>|[$\\]", "", piece))
            section = html.escape(re.sub(r"\s+", " ", section).strip())
        out.append(piece.replace('alt="Figure @@:', f'alt="Figure in section {section}:'))
    return "".join(out)


def render(job):
    lang, source, page = job
    page.parent.mkdir(parents=True, exist_ok=True)
    body = python_body(source, page) if lang == "python" else r_body(source, page)
    page.write_text(re.sub(r"\n{3,}", "\n\n", add_sections(wrap_tables(body))), encoding="utf-8")


def main():
    lang, out = sys.argv[1], pathlib.Path(sys.argv[2])
    folder, end = ("statsPy", ".ipynb") if lang == "python" else ("statsR", ".nb.html")
    jobs = [(lang, f, out / f.parent.name / (f.name[:-len(end)] + ".html"))
            for f in sorted((ROOT / folder / "notebooks").glob("*/*" + end))]
    with multiprocessing.Pool(4) as pool:
        pool.map(render, jobs)
    print(f"{lang}: {len(jobs)} notebooks rendered")


if __name__ == "__main__":
    main()
