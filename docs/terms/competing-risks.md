# Competing risks

**In words.** When another event (for example death) can prevent the event of
interest (for example relapse), treating it as ordinary censoring overstates
the risk of the event of interest.

**Formula.** The cumulative incidence of event type $k$ is

$$\mathrm{CIF}_k(t) = \int_0^t S(u^-)\,h_k(u)\,du$$

where $S$ is the probability of no event of any type yet and $h_k$ the hazard
of type $k$.

**Example.** $1 - \text{Kaplan-Meier}$ for relapse, censoring deaths, can
exceed the true probability of relapsing, because it assumes the dead could
still relapse.

**Where it appears.** [Topic 28](../topics/topic-28-time-course-longitudinal-and-survival-data.md) eq. (28.13); module `28b`.
