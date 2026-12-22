# Function and argument (code)

**In words.** A *function* is a named, reusable piece of code; you *call* it
with *arguments* in brackets and it *returns* a result. Arguments can be given
by position or by name.

**In code.**

| | Python | R |
|---|---|---|
| call a function | `np.mean(w)` | `mean(w)` |
| named argument | `np.std(w, ddof=1)` | `sd(w)` |
| define your own | `def se(x):`<br>`    return np.std(x, ddof=1) / np.sqrt(len(x))` | `se <- function(x) {`<br>`  sd(x) / sqrt(length(x))`<br>`}` |

In Python the *indentation* (the spaces at the start of the line) shows which
lines belong to the function; in R the curly brackets `{ }` do.
