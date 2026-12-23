# Ordinal scoring rules in Python

How much does a forecast miss by when the outcome is *medium*? Score the questions “very low?”, “low or below?”, “medium or below?” and “high or below?” separately. The same construction works with any proper binary loss.

From the [repository](https://github.com/long-mathematics/proper-scoring-rules) root, use Python 3.10 or later. The library has no runtime dependencies. Run the examples immediately or install in a virtual environment for use elsewhere.

```sh
python3 -m examples.forecast
python3 -m unittest discover -s tests
python3 -m pip install .
```

```python
import proper_scoring_rules as ps

q = [0.10, 0.25, 0.35, 0.20, 0.10]
y = 2
print(round(ps.rps(q, y), 4))              # 0.2325
print(round(ps.ranked_log_loss(q, y), 4))  # 0.9982
```

[Examples](../examples/forecast.py) · [Mathematics](../ordinalization/THEORY.md) · [Subranges](../ordinalization/subranges/) · [Audit](AUDIT.md)

## Make a rule once

Supply probabilities in increasing category order. Category numbers start at **zero**. A row has at least two entries, each in [0, 1]. Rows within 1e-12 of unit mass are divided by their actual total when scoring. Lower losses are better. Logs are natural.

```python
import proper_scoring_rules as ps

p = [.60, .20, .20]  # true probabilities for loss, draw, win
q = [.40, .10, .50]  # forecast
rule = ps.ordinalize(ps.brier)
print(round(rule(q, 0), 2))                # 0.61
print(round(rule.expected_loss(p, q), 2))  # 0.53
print(round(rule.entropy(p), 2))           # 0.4
print(round(rule.regret(p, q), 2))         # 0.13
```

Both factories return an immutable `OrdinalRule`. Use `rule(q, y)` or `rule.score(q, y)` for a single observation. In expectations and divergences the **truth comes first**. Entropy is expected truthful loss. Regret is the excess expected loss relative to that baseline.

| Factory | Binary questions for K categories | Default loss |
| --- | --- | --- |
| `ordinalize(loss, *, weights=None, direction="lower", normalize=False)` | K − 1 prefixes, one at each interior cut | `brier` |
| `all_subranges(loss, *, weights=None, direction="lower", normalize=False)` | K(K + 1)/2 nonempty contiguous blocks including the full range | `brier` |

Each event is a Python slice `[start:stop]`, with the stop index excluded. Prefixes have start 0 and stops 1 through K − 1. Blocks are in increasing order of start, then stop. For three categories this gives (0,1), (0,2), (0,3), (1,2), (1,3), (2,3).

- **Loss** can be one binary function or a sequence with one function per event, including zero-weight events. A callback takes a float probability and an integer indicator 0 or 1. It must be deterministic and have finite truthful risk. The library cannot establish propriety of arbitrary callbacks.
- **Weights** can be a sequence in event order or a deterministic function of `(start, stop)`. Choose finite nonnegative weights before seeing the outcome. At least one must be positive for scoring. Zero skips an event even if its log loss would be infinite.
- **Direction** selects the event (`"lower"`), its complement (`"upper"`), or the arithmetic mean of both scores (`"both"`). Complementing changes both probability and bit. For a middle block the complement consists of both outside tails. Weights remain attached to the original events.
- **Scale** defaults to a weighted sum. Set `normalize=True` to divide by the sum of event weights, including the full block for subranges. The wrappers `rps` and `ranked_log_loss` also accept `weights` and `normalize`.

```python
import proper_scoring_rules as ps

# Emphasize the second cut. Use gap lengths as weights for unequal spacing.
weighted = ps.ordinalize(weights=[1, 3], normalize=True)
mixed = ps.ordinalize([ps.brier, ps.log_loss])
# Restrict the blocks to singletons to recover categorical Brier.
singletons = ps.all_subranges(weights=lambda a, b: int(b - a == 1))
print(round(singletons([.4, .1, .5], 0), 2))  # 0.62
print(singletons.identifies(3))                # True
print(ps.ordinalize(weights=[1, 0]).identifies(3))  # False
```

**When is the result strictly proper?** Given strictly proper binary losses, `rule.identifies(K)` decides this on the full simplex. A missing cut can hide a transfer between neighboring categories. Overlapping blocks can recover the information even if individual cuts are missing. The [graph proof](AUDIT.md) explains how the test works. It concerns finite categories. Continuum limits need a [separate argument](../ordinalization/subranges/).

## Choose the binary loss

| Function | Loss for probability q and answer z |
| --- | --- |
| `brier` | (q − z)², one binary component |
| `log_loss` | −log of the probability of the observed answer |
| `spherical_loss` | 1 minus that probability divided by the Euclidean norm of (q, 1 − q) |
| `poisson_loss` | q − z log q, with zero log term when z = 0 |
| `bregman(phi, slope)` | φ(z) − φ(q) − (z − q)g(q), with g a selected subgradient of convex φ |

For a strictly convex generator with finite selected slopes, expected excess loss is the corresponding Bregman divergence. Affine changes to the generator cancel. Use `log_loss` for the singular slopes of negative binary entropy. Impossible observed answers cost infinity under log loss. Expectations ignore answers of true probability zero.

```python
import proper_scoring_rules as ps

cubic = ps.bregman(lambda t: t**3, lambda t: 3*t**2)
balanced = ps.ordinalize(cubic, direction="both")
print(round(balanced.regret([.6, .2, .2], [.4, .1, .5]), 3))  # 0.195
```

## Cumulative divergences

For each cut let u and v be the true and reported cumulative probabilities. Write h(u,v) = u log(u/v) − u + v with the usual extended limits. Each function takes `(truth, forecast, *, weights=None)` and sums the following terms.

| Function | Contribution at one cut |
| --- | --- |
| `cumulative_kl` | h(u,v) |
| `cumulative_residual_kl` | h(1 − u, 1 − v) |
| `paired_kl` | Sum of the preceding two, the Bernoulli KL |
| `cumulative_jeffreys` | Paired KL plus paired KL with truth and forecast exchanged |

The correction −u + v matters for a single tail. **Paired KL equals ranked log regret**. The log loss of an individual observation is obtained by using a point mass as truth. Exchanging the two arguments is a different symmetry from complementing an event. The unhalved Jeffreys sum generally cannot be a proper-score regret.

## Diagnose calibration

```python
import proper_scoring_rules as ps

reports = [[.5, .5], [.5, .5], [.8, .2], [.8, .2]]
d = ps.decompose(reports, [0, 1, 0, 0])
print(d.groups, round(d.refinement, 3), round(d.reliability, 3))  # 2 0.125 0.02

laws = [[.25, .75], [.75, .25], [.6, .4], [.9, .1]]
known = ps.decompose_population(reports, laws, rule=ps.ordinalize(ps.log_loss))
print(round(known.loss, 6))  # 0.631432
```

Both functions accept `rule=` (default RPS) and `sample_weight=` (default equal). Sample weights apply to rows, independently of event weights. Rows are validated before zero-weight rows are dropped. Each distinct full forecast tuple after float conversion forms one group. There is no automatic rounding or binning. **With a unique report for every observation, empirical groups have only one outcome each.** For RPS and log loss the fitted refinement then vanishes, so avoid interpreting the resulting reliability as a population estimate.

For each event, let p be the observed frequency or mean conditional probability within a group, q its report, and m the overall event frequency. Average over groups using their total sample weights and sum over events with the rule's weights. The returned `Decomposition` satisfies

```math
\mathrm{loss} = \mathrm{uncertainty} - \mathrm{resolution} + \mathrm{reliability}
              = \mathrm{refinement} + \mathrm{reliability}.
```

Uncertainty is entropy at m, refinement is mean entropy at p, resolution is mean regret from reporting m instead of p, and reliability is mean regret from reporting q instead of p.

- With known row laws, refinement splits into `grouping` (mean regret from using the group law) and `irreducible` (mean row entropy). Both are `None` for observed labels alone.
- When all active losses are built-in Brier or log and reliability is finite, `adjustment + post_adjustment` equals reliability. For Brier these are squared mean error and residual variance. For log, a common shift of the log odds at each event matches its aggregate frequency. See the [derivation](AUDIT.md). For other losses or infinite reliability both fields are `None`.

These are diagnostics. The Brier shift can leave [0, 1], and separate adjustments can violate the ordering of cumulative probabilities. The package does not return them as a recalibrated distribution. For background see [Kull and Flach (2015)](https://research-information.bris.ac.uk/ws/portalfiles/portal/76351926/2015_ecml_decomposition_cameraready.pdf).

## Cost and precision

Threshold scores use O(K) event operations. Uniform all-subranges Brier with `weights=None` also uses O(K) operations for realized loss and regret. Other subrange calculations, including expected loss, enumerate O(K²) events. Calibration visits each event for each observation. The log adjustment uses up to 80 bisection steps per event.

Inputs are converted to binary64. Integer prefix sums of their exact binary ratios preserve small block masses. Built-in Brier, spherical, log and one-sided KL calculations can use both tails separately. A custom callback receives one rounded probability. Very small differences can round away, especially when subtracting risks for a custom loss. See [numerical checks and limits](AUDIT.md).
