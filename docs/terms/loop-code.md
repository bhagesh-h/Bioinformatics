# Loop (code)

**In words.** Repeating a block of code, once for each element of a sequence.
Used here mostly to repeat a simulated experiment many times.

**In code.**

| Python | R |
|---|---|
| `for n in [5, 20, 100]:`<br>`    print(n)` | `for (n in c(5, 20, 100)) {`<br>`  print(n)`<br>`}` |
| a list built by a loop: `[x ** 2 for x in range(5)]` | `sapply(0:4, function(x) x^2)` |

`range(5)` in Python gives 0, 1, 2, 3, 4; `0:4` in R gives the same.
