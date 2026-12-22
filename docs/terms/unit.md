# Unit

**In words.** The thing a measurement is made *on*: one mouse, one patient,
one tissue sample. Also called the *experimental unit* or *sampling unit*.

**Formula.** Units are indexed $i = 1, \dots, n$. If you take several
measurements on each unit, a second index counts them:

$$y_{ij} = \text{measurement } j \text{ on unit } i,\qquad i = 1,\dots,n,\quad j = 1,\dots,m$$

where $n$ is the number of units and $m$ the number of measurements per unit.

**Example.** 3 mice ($n = 3$), 4 cells imaged per mouse ($m = 4$): 12 numbers,
but only 3 units. $y_{23}$ is the third cell of the second mouse.

**Where it appears.** [§0.2](../topics/basics-02-variables-the-things-you-measure.md), Topic 1; modules `F1`, `01`.
