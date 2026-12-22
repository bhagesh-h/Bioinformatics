# Median

**In words.** The middle value once the data are sorted. Half the values lie
below it and half above. Unlike the mean, it barely moves when one value is
extreme.

**Formula.** Sort the values $y_{(1)} \le y_{(2)} \le \dots \le y_{(n)}$. Then

$$\text{median} = \begin{cases} y_{((n+1)/2)} & n \text{ odd} \\ \tfrac{1}{2}\big(y_{(n/2)} + y_{(n/2+1)}\big) & n \text{ even}\end{cases}$$

where $y_{(k)}$ is the $k$-th smallest value (the brackets mean "sorted").

**Example.** 21.9, 22.1, 23.0, 24.8, 25.5: the median is the 3rd value, 23.0 g.
Replace 25.5 by 255: the mean jumps to 69.4 but the median stays 23.0.

**In code.**

| Python | R |
|---|---|
| `np.median(weight)` | `median(weight)` |

**Where it appears.** [§0.5](../topics/basics-05-distributions.md); modules `F1`, `03`.
