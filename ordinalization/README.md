# Ordinalization

[All-subranges scoring and continuum limits](subranges/) · [June 2019 discussion](history/june-2019/)

An ordered forecast can be scored by asking a binary question at every cut. For example, a three-category forecast gives two questions, whether the outcome is at most 1 and whether it is at most 2. Quadratic loss gives the ranked probability score. Expected excess log loss gives a sum of Bernoulli KL divergences.

[Theory and proofs](THEORY.md) · [Proof audit and literature](AUDIT.md) · [January 2021 posts](history/README.md) · [Checks](check.py)

- **Recognition.** The loss difference for adjacent outcomes must depend only on their separating cumulative probability. Under strict propriety this also suffices.
- **Symmetries.** Complementing both event labels preserves proper regret. Averaging with the transpose preserves it only for quadratic cut losses.
- **Grid changes.** Insertion of empty categories, compatibility at the extremes and translation invariance force gap-length weighting.
- **Goodness of fit.** Empirical regret under one fixed threshold measure cannot have a universal null law under the bounded-risk conditions in the note.
- **Optimal betting.** A single complete market with a common utility cannot represent even the first adjacent contrast of a strictly proper ranked loss on three or more categories. The obstruction survives outcome offsets and gives uniform approximation bounds.

Research notes, with priority open for the market obstruction. [Return to the main project](../README.md).
