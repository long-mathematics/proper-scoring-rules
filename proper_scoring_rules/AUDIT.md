# Implementation audit · 23 December 2026

Version 0.1.0 covers finite ordered distributions. This is a self-audit with independently derived reference calculations. No external reviewer participated. The tests use the public API. Their reference sums, perturbations and decimal calculations do not call private scoring routines.

Run `python3 check.py` at the repository root for all research and library checks, or `python3 -m unittest discover -s tests -v` for the library alone. Run `python3 -m examples.forecast` to reproduce the tables. The [theory review](../ordinalization/AUDIT.md) separately discusses provenance and proof scope.

## What does the operator guarantee?

Write P for truth and Q for a report. For each active event A, linearity of expectation turns its contribution into the binary regret at P(A), Q(A), multiplied by its weight. Complementing both probabilities just evaluates the same binary rule on the complementary event. Thus all contributions are nonnegative under proper binary losses, including when two orientations are averaged. For strictly proper components with finite truthful risk, equality holds exactly when every active event has the same probability under P and Q.

Let eᵢ be the difference of the first i cumulative masses, so e₀ = eₖ = 0 for K categories. Equality on block [a,b) means eₐ = eᵦ. Draw an undirected edge for each positive-weight block. The report is identified exactly when every vertex is reachable from at least one endpoint. Indeed propagation forces all errors to zero. Conversely, on a component touching neither endpoint, assign a small common nonzero error and zero elsewhere. Add successive differences of those errors to a uniform distribution. The result stays positive for small enough perturbations, keeps total mass one and agrees on every active event. This proves the criterion implemented by `identifies`. It assumes the full simplex and concerns the events alone. A user-supplied constant loss can still destroy strictness.

## Independent identities

**All-subranges Brier.** For a single observation take the second distribution to be its point mass. For regret use the two distributions directly. Each squared block error is a squared difference between two entries of e. Expanding the pairwise sum gives

```math
\sum_{a<b}(e_b-e_a)^2
= (K+1)\sum_{i=0}^{K}(e_i-\bar e)^2.
```

Both exterior zeros count. Dividing by K(K+1)/2 for the normalized version gives the factor 2/K. The implementation uses centered errors. The oracle enumerates every interval and sums rational masses from scratch.

**Bregman regret.** In the expected loss from a generator φ, the term involving the observed value φ(Z) cancels when subtracting truthful risk. What remains is φ(p) − φ(q) − (p − q)g(q). For the one-sided Poisson loss this becomes p log(p/q) − p + q. Adding the complementary term cancels the linear correction. The transpose sum in `cumulative_jeffreys` has no factor of one half.

**Calibration.** Work separately on each event. Let t be the conditional probability of a row, p its mean in a group of identical reports q, and m the overall mean. Write H for truthful risk and D for regret. Conditional on a group, expected loss at any fixed report is affine in t. Thus averaging H(t) + D(t,p) within that group gives H(p). Repeating this argument for m gives the first two identities below. The third requires the row laws.

```math
\begin{aligned}
L &= E H(p)+E D(p,q),\\
E H(p) &= H(m)-E D(p,m),\\
E H(p) &= E H(t)+E D(t,p).
\end{aligned}
```

For Brier, split the mean squared group error into the squared mean error and the variance. For log, on groups with interior q use adjusted probabilities r whose log odds equal the original log odds plus c. Choose c so the weighted mean of r equals the weighted mean of p. The mean is continuous and strictly increasing in c if any group is free. At boundary means use the corresponding limit. Deterministic reports with finite risk already match p and stay fixed.

```math
D(p,q)-D(p,r)-D(r,q)=(p-r)c
```

Here D is Bernoulli KL. Averaging kills the right side. At an extreme target every free p equals its limiting r, so the same decomposition holds directly. The resulting sum separates adjustment, remaining calibration error, grouping and irreducible risk when all four are available. No claim of joint feasibility is made for independently adjusted block probabilities.

## Tests and findings

| Check | Independent comparison |
| --- | --- |
| [Scores](../tests/test_rules.py) | Enumerate positive rational laws with denominator 8 for K = 2 through 5 and every outcome. Compare exact block and prefix sums. Test block regret on all pairs of denominator-7 three-category laws. |
| Strictness | Compare realized-loss expectations over all denominator-6 three-category pairs with the reported regret for five losses and both event families. This is a regression check. The proof above supplies the general result. |
| Identifiability | For K = 2, 3, 4, enumerate all 1,096 choices of active intervals. Compare graph reachability with direct block sums of every nonzero binary cumulative perturbation. |
| Divergences | Calculate each tail independently, including structural zeros. Compare near-equal probabilities as close as 2⁻⁵⁰ with 90-digit decimal logarithms. |
| [Calibration](../tests/test_calibration.py) | Hand-computed weighted binary cases, population grouping, direct row risks and equal-size groups with odds 1/4 and 1. When their target rates sum to one, the adjusted odds must multiply to one, giving the exact multiplier 2. |
| Stress | Seed 123, 1,200 four-row binary experiments with probabilities down to the smallest positive binary64 value. Verify finite components and the log adjustment identity within 5 × 10⁻¹⁰ absolute error. |

Three numerical failure modes led to regression tests.

1. Subtracting rounded cumulative probabilities can erase a small interior mass. Prefixes now sum the exact integer numerators of the converted floats over a common power-of-two denominator. Both tails are divided by total mass separately.
2. An adjusted logit can be finite even when conversion to a probability rounds to zero. The residual log risk now uses the shifted logit directly in that regime. The largest absolute decomposition residual in the seeded stress run on Python 3.12 was about 1.46 × 10⁻¹¹.
3. Directly subtracting two spherical risks gave a negative regret near an equal split. Rationalizing the difference gives the squared determinant divided by the reported norm times the sum of the norm product and the dot product. For binary vectors the determinant is the probability difference. This form avoids cancellation.

**Limits.** The package uses floating point. Positive mixture components below representable precision are floored at the smallest positive float to retain their support. True zeros stay zero. Very small regrets can underflow. Extremely large weight sums can overflow, and event weights that underflow during normalization are rejected. Custom loss regret uses risk subtraction and may suffer cancellation. Numerical tests cannot certify arbitrary callbacks, recover unknown conditional laws from single labels or justify passing to a continuum limit.
