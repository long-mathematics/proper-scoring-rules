# Proper scoring rules

## Ordinal forecasts

[Ordinalization and cumulative Bregman divergences](ordinalization/) covers ranked scores, symmetries and a complete-market obstruction for three or more outcomes. See the [proof audit and priority review](ordinalization/AUDIT.md) and [January 2021 posts](ordinalization/history/).

[All-subranges scoring](ordinalization/subranges/) characterizes strictness and stability in the continuum limit. [June 2019 discussion](ordinalization/history/june-2019/)

## Optimal gambling

Which probability scores can a gambler realize as utility of an optimal portfolio at fixed odds?

The [representation theorem](THEORY.md) gives an exact test for finite strictly proper rewards on an open finite simplex. It allows ties and discontinuous selections. A separate extension covers finite boundary rewards with compact wealth and continuous strictly increasing utility.

| Exact score | What is identified on the feasible range |
| --- | --- |
| Three or more outcomes | Prices and utility up to positive affine changes of wealth |
| Binary, unequal prices | The same, with reconstruction by iteration |
| Binary, equal prices | Prices and a family of utilities described by odd transformations |

The minimum of the optimal expected reward identifies prices. For equal binary prices, symmetry of that expected reward is necessary and sufficient. The multinomial Brier score fails the fixed-budget test for three or more outcomes.

- [Main proofs and binary classification](THEORY.md)
- [Differential recognition, information geometry, sequential gambling and divergence axioms](EXTENSIONS.md)
- [Proof audit, counterexamples and limits](AUDIT.md)
- [Reproducible checks](check.py) run with `python3 check.py` using the standard library.
- [Optimal gambling](https://github.com/long-mathematics/optimal-gambling) covers sequential stake and stopping problems.

Research notes under review. Open directions include incomplete markets, stable inversion from noisy scores, and boundary scores with infinite penalties. No claim of publication priority.

## Related work

- [Jose, Nau and Winkler (2008), Scoring Rules, Generalized Entropy, and Utility Maximization](https://people.duke.edu/~rnau/scoring_rules_and_generalized_entropy.pdf)
- [Chen and Pennock, A Utility Framework for Bounded-Loss Market Makers](https://arxiv.org/abs/1206.5252)
- [Jiao et al., Information Measures: the Curious Case of the Binary Alphabet](https://arxiv.org/abs/1404.6810)

[MIT license](LICENSE)
