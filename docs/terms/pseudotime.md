# Pseudotime

**In words.** A number assigned to each cell giving its position along an
inferred process such as differentiation. It is an *ordering*, with no units:
equal steps are not equal amounts of real time.

**Formula.** Each cell's projection onto a curve $f$ fitted through the data:
$\lambda_i = \arg\min_\lambda \|\mathbf{z}_i - f(\lambda)\|$.

**Where it appears.** [Topic 41](../topics/topic-41-trajectory-inference-and-pseudotime.md) eq. (41.1); module `41`.
