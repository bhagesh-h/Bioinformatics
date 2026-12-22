# Variable

**In words.** A property that can take different values from one thing to the
next: a mouse's weight, a gene's read count, a patient's age.

**Formula.** A variable is written as a capital letter, and its value for the
$i$-th thing as a lower-case letter with an index:

$$Y \quad\text{(the variable)},\qquad y_1, y_2, \dots, y_n \quad\text{(its observed values)}$$

where $Y$ names the property, $y_i$ is its value for thing number $i$, and $n$
is how many things you measured.

**Example.** Weight of five mice: $y_1 = 22.1$, $y_2 = 24.8$, $y_3 = 23.0$,
$y_4 = 25.5$, $y_5 = 21.9$ grams. Here $Y$ = "weight" and $n = 5$.

**In code.**

| Python | R |
|---|---|
| `weight = [22.1, 24.8, 23.0, 25.5, 21.9]` | `weight <- c(22.1, 24.8, 23.0, 25.5, 21.9)` |

**Where it appears.** [§0.2](../topics/basics-02-variables-the-things-you-measure.md); module `F1`.
