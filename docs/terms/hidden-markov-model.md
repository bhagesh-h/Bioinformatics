# Hidden Markov model

**In words.** A model in which an unseen state (such as copy-number loss,
normal, gain) moves along a sequence as a Markov chain, and each observation
is a noisy reading of the current state. It segments noisy ordered data.

**Formula.** The Viterbi recursion $V_t(j) = \log f(y_t \mid j) + \max_i[V_{t-1}(i) + \log P_{ij}]$
finds the most likely state path, where $P_{ij}$ is the probability of moving
from state $i$ to $j$ and $f$ the distribution of an observation in a state.

**Where it appears.** [Topic 50](../topics/topic-50-time-rhythms-and-hidden-states.md); module `50`.
