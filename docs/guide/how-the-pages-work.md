# How the pages work

There are two kinds of reading page, and every page of a kind has the same
parts, so you can find what you need without reading from the top.

## Topic pages

`docs/topics/` holds one page per topic: the mathematics behind one module.
Part 0 (the pages starting "0.") assumes no mathematics beyond arithmetic.

| Part | What it gives you |
|---|---|
| **Notebook** | the Python and R notebooks that run this topic, and its step in the reading order |
| **The question** | the scientific question the mathematics is built to answer |
| **Model** | the probability statement that defines what is estimated |
| **Key equations** | numbered, derived, and explained term by term |
| **Assumptions** | what must be true, and what breaks when it is not |
| **Diagnostics** | how to check the assumptions on real data |
| **Decision rules** | the practical "if... then" summary |
| **Why this topic matters** | the decision it supports and the data to practise on |
| **Real data to try** | a public dataset the module is modelled on (applied topics) |

Equations are numbered `(topic.index)`: equation `(11.4)` is the fourth
equation of Topic 11. The modules refer to these numbers in their text and
comments. Symbols used everywhere are listed in [Notation](notation.md).

## Term pages

`docs/terms/` holds one page per word the course relies on.

| Part | What it gives you |
|---|---|
| **In words** | the idea in one or two plain sentences |
| **Formula** | the precise version, with every symbol defined straight after it |
| **Example** | the formula applied to small numbers you can check by hand |
| **Picture** | a figure, when seeing it helps |
| **In code** | the same calculation in Python and in R |
| **Where it appears** | the topics and modules that use it |

The first use of a term on a topic page, and in each module, links to its
term page.
