# Data frame (code)

**In words.** A table: one row per unit, one column per variable, and columns
can hold different types (numbers, labels). It is how real datasets are
stored.

**In code.**

| Python (pandas) | R |
|---|---|
| `df = pd.DataFrame({"mouse": [1, 2], "weight": [22.1, 24.8]})` | `df <- data.frame(mouse = c(1, 2), weight = c(22.1, 24.8))` |
| `df["weight"].mean()` | `mean(df$weight)` |
