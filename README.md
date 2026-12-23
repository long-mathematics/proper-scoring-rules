# Proper scoring rules

**Christopher D. Long**

How should we compare probability forecasts? Can a score reveal the preferences of a gambler? And when we move from a few ordered categories to a continuous scale, can we lose the incentive to report probabilities honestly?

[Ordinalization in Python](#ordinalization-in-python) · [Research map](#research-map) · [Open questions](#open-questions) · [Reproduce the results](#reproduce-the-results)

## The team lost. Which forecast was better?

Forecast A gave the loss a higher probability. Forecast B was much more confident the team would fail to win.

![Forecast A assigns 40% to a loss, 10% to a draw and 50% to a win. Forecast B assigns 30%, 60% and 10%. The probability of a loss or draw is 50% for A and 90% for B.](ordinalization/match.svg)

| Scoring rule | What it measures | A | B |
| --- | --- | ---: | ---: |
| Log loss | Surprise at the result | **0.916** | 1.204 |
| Brier score | Squared errors across the three outcomes | **0.62** | 0.86 |
| Ranked probability score (RPS) | Squared errors at the two thresholds | 0.61 | **0.50** |
| Ranked log loss | Surprise at the two threshold answers | 1.609 | **1.309** |

Lower is better within each row. The ranked rules ask *Did the team lose?* and *Did it lose or draw?* Both answers were yes. B’s advantage on the second question outweighs A’s advantage on the first.

All four rules are **strictly proper**. Reporting the true probabilities uniquely minimizes expected loss. That still leaves room for disagreement about which of two imperfect forecasts is better, even over many matches.

<details>
<summary>Check the arithmetic and see why the disagreement persists</summary>

We use natural logarithms and sum the components without dividing by the number of categories or thresholds.

| Loss | A | B |
| --- | --- | --- |
| Log | −ln(0.4) | −ln(0.3) |
| Brier | 0.6² + 0.1² + 0.5² | 0.7² + 0.6² + 0.1² |
| RPS | 0.6² + 0.5² | 0.7² + 0.1² |
| Ranked log | −ln(0.4 × 0.5) | −ln(0.3 × 0.9) |

Suppose the true probabilities are 60% loss, 20% draw and 20% win. **Regret** is the extra expected loss from using a forecast instead of the truth. The Brier regrets are **0.14 for A** and 0.26 for B. The RPS regrets are 0.13 for A and **0.10 for B**. Even if we knew the true distribution, the choice of score would still matter.

</details>

**Should a near miss get credit?** [Constantinou and Fenton](https://doi.org/10.1515/1559-0410.1418) argue for respecting the ordering of football results. [Wheatcroft](https://arxiv.org/abs/1908.08980) challenges that criterion and finds that log loss performs better in two simulations. A useful starting point is to decide which events matter to the forecast user before comparing models.

## Ordinalization in Python

Imagine forecasting river levels from *very low* to *very high*. Two forecasts can give the same probability to *medium* while disagreeing sharply about the risk of flooding. If the river ends up at *medium*, ordinary log loss gives the forecasts the same score. How can we reward a good estimate of the upper tail?

**Ordinalization** turns one forecast into a series of yes-or-no questions. At each boundary, add up the probabilities on the lower side and score whether the observation fell on that side. Asking the complementary questions gives the descending version. For symmetric binary losses the two give the same answer.

![River levels from very low to very high have probabilities 10%, 25%, 35%, 20% and 10%. With medium observed, the cumulative forecasts 10%, 35%, 70% and 90% face answers no, no, yes and yes.](ordinalization/thresholds.svg)

With binary Brier loss, the four errors contribute **0.0100 + 0.1225 + 0.0900 + 0.0100 = 0.2325**. That sum is the ranked probability score. Switch to binary log loss to get ranked log loss. Its expected excess over truthful reporting is the sum of the binary KL divergences at the cuts.

```python
from proper_scoring_rules import brier, log_loss, ordinalize

levels = [0.10, 0.25, 0.35, 0.20, 0.10]
medium = 2  # Python categories start at zero
print(round(ordinalize(brier)(levels, medium), 4))     # 0.2325
print(round(ordinalize(log_loss)(levels, medium), 4))  # 0.9982
```

Why keep every cut? The cumulative probabilities recover the original distribution by successive differences. Give every cut positive weight and any strictly proper binary loss rewards honest reporting of the whole distribution. Scoring only the flood warning leaves other distinctions invisible.

[Python guide](proper_scoring_rules/) · [Runnable examples](examples/forecast.py) · [Proofs](ordinalization/THEORY.md) · [Implementation audit](proper_scoring_rules/AUDIT.md)

## Research map

| Line of research | What we compare or establish |
| --- | --- |
| [Ordinal forecasts](ordinalization/) | How do we recognize a threshold score? Compare its losses for neighboring outcomes. |
| [Symmetry and divergence](ordinalization/THEORY.md#2-which-symmetries-survive) | Why can we pair the two tails of a distribution, yet usually lose the scoring interpretation when we average both directions of a divergence? |
| [Calibration and goodness of fit](ordinalization/THEORY.md#5-continuous-distributions-and-goodness-of-fit) | When does an empirical scoring discrepancy have the same sampling distribution under different null models? |
| [Intervals and stability](ordinalization/subranges/) | If strict propriety fails on a continuum, two finite samples can always demonstrate the failure for interval scores. |
| [Gambling and utility](gambling/) | Recover market prices and determine when an exact score identifies the utility function, even with tied optimal bets. |
| [Information geometry](gambling/EXTENSIONS.md#risk-tolerance-and-the-local-metric) | How risk tolerance controls the local cost of a forecasting error, with the Fisher metric as the logarithmic case. |
| [Sequential decisions](gambling/EXTENSIONS.md#sequential-trading) | Why repeated trading can reproduce a single fixed budget, and how charging separately for capital changes the attainable scores. |

## What can go wrong when we score more events?

On a finite scale, scoring every contiguous block distinguishes every pair of forecasts. On the unit interval, almost every interval chosen by two uniform endpoints misses both 0 and 1. A forecast concentrated at 0 can therefore get **zero loss when the outcome is 1**.

![For point forecasts, the interval-only loss peaks halfway across the scale and falls back to zero. Adding threshold scores makes the loss rise all the way to distance one.](ordinalization/subranges/distance.svg)

For point forecasts at distance $`d`$, integrating squared error over the triangle of interval endpoints gives $`d(1-d)`$. Adding the squared error at every threshold raises the loss to $`d(2-d)`$. Even one extra threshold of positive weight restores strict propriety, but very different distributions can still score almost identically. [Why identification and stability differ](ordinalization/subranges/THEORY.md#4-uniform-survival-along-a-sequence)

## Can you reproduce a score by betting?

Imagine splitting a fixed bankroll among bets on a loss, a draw and a win. Can the utility of your optimal payout reproduce a ranked score?

**A single fixed budget rules this out** in a complete market with a common increasing concave utility. Hold the probability of losing fixed and move probability between a draw and a win. For a threshold score, the reward difference between losing and drawing stays fixed. At fixed odds, either event can offer better value as the draw probability changes. An optimal allocation must respect that ordering. This conflict rules out an exact match across all forecasts.

[The proof](ordinalization/THEORY.md#6-complete-market-impossibility-including-outcome-shifts) also explains why separately funded binary bets can reproduce RPS and ranked log loss.

## Open questions

- How closely can a single market approximate RPS? Are the [lower bounds](ordinalization/THEORY.md#quantitative-corollary) sharp?
- How reliably can we recover utility from noisy observations of a score?
- With a fixed sampling budget, which intervals best distinguish forecasts that differ by a given Wasserstein distance?

## Reproduce the results

From the repository root, run `python3 -m examples.forecast` for the worked examples or `python3 check.py` for the research and library tests. Both use Python 3.10+ and the standard library. To use the package in another project, run `python3 -m pip install .` in a virtual environment. The research notes include proofs, counterexamples and literature comparisons. Priority remains open for some results.

**Proof reviews** · [Gambling](gambling/AUDIT.md) · [Ordinal scores](ordinalization/AUDIT.md) · [Subranges](ordinalization/subranges/AUDIT.md)

**Project history** · [June 2019 discussion](ordinalization/history/june-2019/) · [January 2021 posts](ordinalization/history/) · [MIT license](LICENSE)
