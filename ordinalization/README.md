# Ordinalization

An ordered forecast can be scored by asking a binary question at every cut. For example, a forecast on categories 1, 2 and 3 gives two questions, whether the outcome is at most 1 and whether it is at most 2. Quadratic loss gives the ranked probability score. Expected excess log loss gives a sum of Bernoulli KL divergences.

[Theory and proofs](THEORY.md) · [Proof audit and literature](AUDIT.md) · [All subranges](subranges/) · [Checks](check.py)

The [Python library](../proper_scoring_rules/) implements these constructions with zero-based categories. Try [the worked examples](../examples/forecast.py) or read the [implementation audit](../proper_scoring_rules/AUDIT.md).

- **Recognition.** The loss difference for adjacent outcomes must depend only on their separating cumulative probability. Under strict propriety this also suffices.
- **Symmetries.** Complementing both event labels preserves proper regret. Averaging with the transpose preserves it only for quadratic cut losses.
- **Grid changes.** Insertion of empty categories, compatibility at the extremes and translation invariance force gap-length weighting.
- **Goodness of fit.** Empirical regret under one fixed threshold measure cannot have a universal null law under the bounded-risk conditions in the note.
- **Optimal betting.** A single complete market with a common utility cannot represent even the first adjacent contrast of a strictly proper ranked loss on three or more categories. The obstruction survives outcome offsets and gives uniform approximation bounds.

[Project overview](../README.md) · [June 2019 discussion](history/june-2019/) · [January 2021 posts](history/)
