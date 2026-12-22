# Indexing (code)

**In words.** Picking out elements of a vector by position. **Python counts
from 0; R counts from 1**, which is the most common source of off-by-one
mistakes when moving between them.

**In code.**

| What | Python | R |
|---|---|---|
| first element | `w[0]` | `w[1]` |
| first two | `w[0:2]` (stops *before* 2) | `w[1:2]` (includes 2) |
| elements above 23 | `w[w > 23]` | `w[w > 23]` |
