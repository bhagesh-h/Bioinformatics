# 0.1 What statistics is actually for

You did an experiment on six mice. You want to say something about mice in
general.

That sentence contains the whole problem. You measured **six** animals, but you
want to make a claim about **all** animals of that kind - including the ones
you did not measure and never will. Statistics is the set of tools for doing
that honestly: for saying how far a conclusion drawn from the few reaches
toward the many, and for being explicit about how often that reach fails.

Three things follow, and they shape everything else in this course.

**Your data is not the answer. It is evidence about the answer.** The average
of your six mice is not "the effect". It is one noisy glimpse of the effect. Run
the experiment again with six different mice and you get a different number.
Statistics is largely the study of *how different* that second number would be.

**Uncertainty is not failure.** A result reported without uncertainty is not a
stronger result, it is a less honest one. "The treatment lowered the marker by
2.3 [units](../terms/unit.md)" is worth much less than "by 2.3 units, and the data are consistent
with anywhere from 0.4 to 4.2".

**Most errors are errors of judgement, not arithmetic.** Computers do the
arithmetic. What goes wrong is deciding what counts as an independent
observation, what question you are actually answering, and what you decided
*after* looking at the data. Those are the subject of this course.

## Two jobs statistics does

| Job | The question | Example |
|---|---|---|
| **Description** | What happened in the data I have? | "The treated mice averaged 12.4 units." |
| **Inference** | What does that imply about data I do *not* have? | "Treatment changes the marker by 2.3 units (95% CI 0.4 to 4.2)." |

Description is arithmetic and is never wrong. Inference is a *leap* - from the
measured to the unmeasured - and it is the leap that can fail. Almost every
technique in this course exists to make one particular leap safer.

<!-- BEGIN crossref:nav -->
---

Next: [0.2 Variables: the things you measure](basics-02-variables-the-things-you-measure.md) | [All topics](../../README.md#topics)
<!-- END crossref:nav -->
