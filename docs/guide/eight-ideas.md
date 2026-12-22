# The eight ideas that keep coming back

The notebooks are many; the ideas are few. For any new dataset, ask these
eight questions.

| Idea | The question | Taught first in | A typical trap |
|---|---|---|---|
| Unit of replication | What is $n$? | F1, 01, 14 | Cells are not replicates (21); spots are not patients (27); repeated IDs (C5) |
| Distribution | What process made these numbers? | F3, 04, 13 | Counts that vary more than Poisson allows (13, 20) |
| Uncertainty | How well is this known? | F4, F5, 05 | Reading a p-value as the chance the null is true (06) |
| Many questions | How many tests did I run? | 08, 36 | Correlated outcomes counted as independent tests (55) |
| Borrowing strength | What can be pooled across genes or groups? | 14, 33 | Raw per-gene variances with 3 samples (20, 57) |
| Confounding and batch | What else could explain this? | F6, 01, 19 | Cell mix in an EWAS (53); population structure (24) |
| Leakage and validation | Will it hold on new data? | 31 | Choosing a model on the data that test it (48, 54) |
| Estimand | What exactly is being estimated? | 01, 32 | "Significant in men, not in women" (12); age acceleration as a difference (54) |

The numbers are notebook numbers; each notebook's maths is on the matching
topic page (notebook 13 goes with
[Topic 13](../topics/topic-13-generalised-linear-models.md)).
