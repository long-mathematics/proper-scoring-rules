# Proper scoring rules

**Christopher D. Long**

A scoring rule is *strictly proper* if reporting your true probabilities uniquely minimizes your expected loss. This project asks how to preserve that incentive when outcomes are ordered, and which scores can arise from optimal bets at fixed odds.

## Why order matters

Suppose a team loses. A forecast that put all its probability on a draw and one that predicted a win with certainty get the same Brier score. The ranked probability score counts how many thresholds each forecast missed. With unit weights, the draw costs **1** and the win costs **2**.

What happens if we score every interval instead? On the unit interval, a surprising problem appears. A forecast at one endpoint can incur **zero loss** when the outcome is at the opposite endpoint.

![Point forecasts on the unit interval. Scoring intervals alone gives zero loss at both endpoints of the distance scale. Adding thresholds makes loss increase with distance.](ordinalization/subranges/distance.svg)

For point forecasts at distance $`d`$, integrating squared error over all pairs of interval endpoints gives $`d(1-d)`$. Adding the squared error at every threshold raises the loss to $`d(2-d)`$. [Derivation and conditions for strict propriety](ordinalization/subranges/THEORY.md)

## Research notes

| Topic | Main question |
| --- | --- |
| [Ordinal forecasts](ordinalization/) | How can we recognize a score built from binary thresholds? |
| [All subranges](ordinalization/subranges/) | When does a continuum of interval probabilities distinguish every pair of distributions? |
| [Optimal gambling](gambling/) | Can a score reveal the market prices and the gambler’s utility? |

The ordinal and gambling questions meet in an impossibility theorem. With three or more ordered outcomes, a single complete market with a fixed budget and common concave utility cannot reproduce a strictly proper threshold score, even after adding outcome-specific constants. [Proof and approximation bounds](ordinalization/THEORY.md#6-complete-market-impossibility-including-outcome-shifts)

## Reproduce the checks

Run `python3 check.py` from the repository root. The checks use only the Python standard library. Each topic includes proofs and a separate discussion of assumptions, counterexamples and prior work. These are working research notes. Publication priority remains open.

[June 2019 discussion](ordinalization/history/june-2019/) · [January 2021 posts](ordinalization/history/) · [MIT license](LICENSE)
