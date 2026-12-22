# Selection bias and immortal time

**In words.** Bias created when who ends up in a group depends on the outcome.
*Immortal time* is a common form: to be classed as "responder" a patient must
survive long enough to respond, so responders look protected even if the
label means nothing.

**Formula.** Comparing groups defined after time zero credits the
event-free time before the label to that group. A *landmark* analysis fixes it
by starting the clock at the time the label is known:

$$\text{analyse only patients alive at } t_L,\ \ \text{with time measured from } t_L$$

**Where it appears.** Topics [28](../topics/topic-28-time-course-longitudinal-and-survival-data.md), [45](../topics/topic-45-longitudinal-and-time-varying-causal-inference.md); modules `28b`, `45`.
