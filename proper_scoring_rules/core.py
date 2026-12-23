"""Finite ordered forecasts. Losses are minimized. Categories start at zero."""
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from math import fsum, hypot, inf, isfinite, isnan, log, log1p
from operator import index
from typing import Literal

Loss = Callable[[float, int], float]
Weights = Iterable[float] | Callable[[int, int], float] | None
Pair = tuple[float, float]  # event probability, complementary probability


def _index(y, k):
    if isinstance(y, bool):
        raise ValueError("use an integer category, not a boolean")
    try:
        i = index(y)
    except TypeError:
        raise ValueError("category must be an integer") from None
    if not 0 <= i < k:
        raise ValueError(f"category must be in [0, {k})")
    return i


def _number(x):
    if isinstance(x, (bool, str, bytes)):
        raise ValueError("expected a nonnegative finite number")
    x = float(x)
    if not isfinite(x) or x < 0:
        raise ValueError("expected a nonnegative finite number")
    return x


def _binary(p, z):
    p = _number(p)
    if p > 1:
        raise ValueError("binary probability exceeds one")
    return p, _index(z, 2)


def _neglog(p, complement):
    if p == 0:
        return inf
    return -log1p(-complement) if p > 0.5 else -log(p)


def brier(p: float, z: int) -> float:
    """Squared error of one event, not the sum over both labels."""
    p, z = _binary(p, z)
    return (p - z) ** 2


def log_loss(p: float, z: int) -> float:
    """Binary logarithmic loss in nats, with infinite loss for impossibility."""
    p, z = _binary(p, z)
    return _neglog(p, 1-p) if z else _neglog(1-p, p)


def poisson_loss(p: float, z: int) -> float:
    """One-sided loss p - z log p, used for cumulative KL."""
    p, z = _binary(p, z)
    return p + log_loss(p, z) if z else p


def spherical_loss(p: float, z: int) -> float:
    """One minus the binary spherical reward."""
    p, z = _binary(p, z)
    return _spherical((p, 1-p), z)


def _spherical(q, z):
    # Rationalize 1 - probability_of_observation / norm.
    norm = hypot(*q)
    return q[z]**2 / (norm * (norm + q[1-z]))


def bregman(phi: Callable, slope: Callable) -> Loss:
    """Binary loss from a convex function and a finite selected subgradient."""
    def loss(p, z):
        p, z = _binary(p, z)
        return phi(z) - phi(p) - (z-p)*slope(p)
    return loss


class _Mass:
    """Exact prefix sums of input floats, rounding only at the event boundary."""
    def __init__(self, row):
        xs = tuple(map(_number, row))
        if len(xs) < 2 or max(xs) > 1 or abs(fsum(xs)-1) > 1e-12:
            raise ValueError("expected at least two probabilities summing to one")
        self.row = xs
        # All denominators are powers of two. Avoid subtracting nearly equal
        # rounded CDFs, which could turn possible events into impossibilities.
        ratios = [x.as_integer_ratio() for x in xs]
        scale = max(d for _, d in ratios)
        self.prefix = [0]
        for n, d in ratios:
            self.prefix.append(self.prefix[-1] + n*(scale//d))

    def pair(self, start, stop):
        n = self.prefix[stop] - self.prefix[start]
        total = self.prefix[-1]
        return n/total, (total-n)/total


def _one_sided(p, q, delta=None):
    """p log(p/q) - p + q, stable for p near q and tiny positive q."""
    if p == 0:
        return q
    if q == 0:
        return inf
    d = p-q if delta is None else delta
    if d == 0:
        return 0.
    if abs(d) < q/100:
        x = d/q
        # (1+x) log(1+x) - x, terms 2 through 10
        return d * fsum((-1)**k*x**(k-1)/(k*(k-1)) for k in range(2, 11))
    ratio_log = log1p(d/q) if abs(d) <= q/2 else log(p)-log(q)
    return p*ratio_log - d


def _score(loss, q, z):
    if loss is log_loss:
        return _neglog(q[0], q[1]) if z else _neglog(q[1], q[0])
    if loss is brier:
        return q[z]**2
    if loss is spherical_loss:
        return _spherical(q, z)
    if loss is poisson_loss and z:
        return q[0] + _neglog(*q)
    result = float(loss(q[0], z))
    if isnan(result) or result == -inf:
        raise ValueError("invalid binary loss")
    return result


def _risk(loss, p, q):
    return fsum(prob*_score(loss, q, z) for z, prob in enumerate(reversed(p)) if prob)


def _regret(loss, p, q):
    if p == q:
        return 0.0
    delta = q[1]-p[1] if min(p[0], q[0]) > .5 else p[0]-q[0]
    if loss is brier:
        return delta**2
    if loss is spherical_loss:
        # Rationalize norm(p) - dot(p,q)/norm(q) using det(p,q) = delta.
        norm_q = hypot(*q)
        dot = p[0]*q[0] + p[1]*q[1]
        return delta**2 / (norm_q * (hypot(*p)*norm_q + dot))
    if loss is log_loss or loss is poisson_loss:
        lower = _one_sided(p[0], q[0], delta)
        if loss is poisson_loss:
            return lower
        return lower + _one_sided(p[1], q[1], -delta)
    return _risk(loss, p, q) - _risk(loss, p, p)


@dataclass(frozen=True)
class OrdinalRule:
    """Callable rule over prefix thresholds or all contiguous blocks."""
    loss: Loss | Iterable[Loss] = brier
    weights: Weights = None
    direction: Literal["lower", "upper", "both"] = "lower"
    normalize: bool = False
    intervals: bool = False

    def __post_init__(self):
        if not callable(self.loss):
            losses = tuple(self.loss)
            if not losses or not all(map(callable, losses)):
                raise TypeError("expected a binary loss or a sequence of losses")
            object.__setattr__(self, "loss", losses)
        if self.direction not in ("lower", "upper", "both"):
            raise ValueError("direction must be lower, upper or both")
        if self.weights is not None and not callable(self.weights):
            object.__setattr__(self, "weights", tuple(map(_number, self.weights)))

    def _events(self, k):
        count = k*(k+1)//2 if self.intervals else k-1
        if isinstance(self.loss, tuple) and len(self.loss) != count:
            raise ValueError(f"expected {count} binary losses")
        weights = self.weights
        if isinstance(weights, tuple) and len(weights) != count:
            raise ValueError(f"expected {count} weights")
        i = 0
        for a in range(k if self.intervals else 1):
            for b in range(a+1, k+int(self.intervals)):
                if weights is None:
                    w = 1.
                elif callable(weights):
                    w = _number(weights(a, b))
                else:
                    w = weights[i]
                if w:
                    loss = self.loss[i] if isinstance(self.loss, tuple) else self.loss
                    yield a, b, w, loss
                i += 1

    def _terms(self, k):
        events = self._events(k)
        if self.normalize:
            events = list(events)
            scale = fsum(w for _, _, w, _ in events)
        else:
            scale = 1.
        active = False
        for a, b, w, loss in events:
            active = True
            weight = w/scale/(2 if self.direction == "both" else 1)
            if not weight:
                raise ValueError("positive event weight underflowed")
            if self.direction != "upper":
                yield a, b, False, weight, loss
            if self.direction != "lower":
                yield a, b, True, weight, loss
        if not active:
            raise ValueError("at least one positive weight is required")

    def identifies(self, k: int) -> bool:
        """Do the positive-weight events determine a K-category distribution?"""
        if isinstance(k, bool) or index(k) < 2:
            raise ValueError("expected at least two categories")
        # Cut errors at both endpoints vanish. Each active [a,b) says
        # the errors at a and b agree. Traverse from both endpoints.
        neighbors = [[] for _ in range(k+1)]
        for a, b, _, _ in self._events(k):
            neighbors[a].append(b)
            neighbors[b].append(a)
        seen = {0, k}
        stack = [0, k]
        while stack:
            for b in neighbors[stack.pop()]:
                if b not in seen:
                    seen.add(b)
                    stack.append(b)
        return len(seen) == k+1

    def _interval_brier(self, p, q=None, y=None):
        # All block errors are pairwise differences among K+1 cut errors.
        # Retain both exterior zeros. Center first to avoid cancellation.
        k = len(p.row)
        cuts = [0., 0.]
        for b in range(1, k):
            left, right = p.pair(0, b)
            if q is None:
                cuts.append(-right if y < b else left)
            else:
                other, tail = q.pair(0, b)
                cuts.append(tail-right if min(left, other) > .5 else left-other)
        mean = fsum(cuts)/(k+1)
        variance_sum = fsum((x-mean)**2 for x in cuts)
        return variance_sum*(2/k if self.normalize else k+1)

    def score(self, forecast: Iterable[float], outcome: int) -> float:
        """Loss on one realized outcome."""
        q = _Mass(forecast)
        k = len(q.row)
        y = _index(outcome, k)
        if self.intervals and self.weights is None and self.loss is brier:
            return self._interval_brier(q, y=y)
        return fsum(w*_score(loss, _oriented(q, a, b, flip), int((a <= y < b) != flip))
                    for a, b, flip, w, loss in self._terms(k))

    __call__ = score

    def _integrate(self, fn, truth, forecast):
        p, q = _Mass(truth), _Mass(forecast)
        if len(p.row) != len(q.row):
            raise ValueError("truth and report must have the same number of categories")
        return fsum(w*fn(loss, _oriented(p, a, b, f), _oriented(q, a, b, f))
                    for a, b, f, w, loss in self._terms(len(p.row)))

    def expected_loss(self, truth, forecast) -> float:
        """Expected loss of the second argument under the first."""
        return self._integrate(_risk, truth, forecast)

    def entropy(self, truth) -> float:
        """Expected loss of a truthful forecast."""
        row = tuple(truth)
        return self.expected_loss(row, row)

    def regret(self, truth, forecast) -> float:
        """Expected excess loss, with stable specialized formulas for KL."""
        if self.intervals and self.weights is None and self.loss is brier:
            p, q = _Mass(truth), _Mass(forecast)
            if len(p.row) != len(q.row):
                raise ValueError("truth and report must have the same number of categories")
            return self._interval_brier(p, q)
        return self._integrate(_regret, truth, forecast)


def _oriented(row, a, b, flip):
    pair = row.pair(a, b)
    return pair[::-1] if flip else pair


def ordinalize(loss=brier, *, weights=None, direction="lower", normalize=False):
    """Score the K-1 prefixes, their complements, or their average."""
    return OrdinalRule(loss, weights, direction, normalize)


def all_subranges(loss=brier, *, weights=None, direction="lower", normalize=False):
    """Score all nonempty contiguous blocks, including the full range."""
    return OrdinalRule(loss, weights, direction, normalize, intervals=True)
