# Vectorised operation (code)

**In words.** An operation written once that acts on every element of a
vector. It replaces an explicit loop and is both shorter and much faster.

**In code.**

| Python | R |
|---|---|
| `w * 2` doubles every element | `w * 2` |
| `np.sqrt(w)` | `sqrt(w)` |
| `(w - w.mean()) ** 2` | `(w - mean(w))^2` |
