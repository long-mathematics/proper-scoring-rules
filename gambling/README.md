# Optimal gambling and proper scores

[Project overview](../README.md) · [Representation theorem](THEORY.md) · [Extensions](EXTENSIONS.md) · [Proof audit](AUDIT.md) · [Checks](check.py)

Which probability scores can a gambler realize as utility of an optimal portfolio at fixed odds?

The [representation theorem](THEORY.md) gives an exact test for finite strictly proper rewards on an open finite simplex. It allows ties and discontinuous selections. A separate extension covers finite boundary rewards with compact wealth and continuous strictly increasing utility.

| Exact score | What is identified on the feasible range |
| --- | --- |
| Three or more outcomes | Prices and utility up to positive affine changes of wealth |
| Binary, unequal prices | The same, with reconstruction by iteration |
| Binary, equal prices | Prices and a family of utilities described by odd transformations |

The minimum of the optimal expected reward identifies prices. For equal binary prices, symmetry of that expected reward is necessary and sufficient. The multinomial Brier score fails the fixed-budget test for three or more outcomes.

The main notes use rewards, so higher is better. The [ordinal notes](../ordinalization/) use losses. The [extensions](EXTENSIONS.md) cover a differential recognition test, risk tolerance, sequential markets and the information geometry of regret.

Open questions include incomplete markets, stable recovery from noisy scores and infinite penalties at the boundary. Run `python3 gambling/check.py` from the repository root.

## Related work

- [Jose, Nau and Winkler (2008), Scoring Rules, Generalized Entropy, and Utility Maximization](https://people.duke.edu/~rnau/scoring_rules_and_generalized_entropy.pdf)
- [Chen and Pennock, A Utility Framework for Bounded-Loss Market Makers](https://arxiv.org/abs/1206.5252)
- [Jiao et al., Information Measures: the Curious Case of the Binary Alphabet](https://arxiv.org/abs/1404.6810)
