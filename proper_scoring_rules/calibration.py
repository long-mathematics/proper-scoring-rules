"""Calibration with exact forecast groups and event-wise diagnostics."""
from dataclasses import dataclass
from math import exp, fsum, isfinite, log, log1p, ulp
from itertools import zip_longest

from .core import (
    OrdinalRule, _Mass, _index, _number, _oriented, _regret, _risk, brier, log_loss,
)


@dataclass(frozen=True)
class Decomposition:
    """Loss = uncertainty - resolution + reliability = refinement + reliability."""
    loss: float
    uncertainty: float
    resolution: float
    reliability: float
    refinement: float
    groups: int
    adjustment: float | None
    post_adjustment: float | None
    grouping: float | None
    irreducible: float | None


def _mean(pairs, weights):
    # Scale before multiplying so subnormal probabilities are not lost
    # just because each observation has small weight.
    def component(j):
        scale = max(p[j] for p in pairs)
        if not scale:
            return 0.
        value = fsum(w*(p[j]/scale) for w, p in zip(weights, pairs))
        return max(ulp(0.), scale*(value/total))

    total = fsum(weights)
    return component(0), component(1)


def _tilt(q, shift):
    if not min(q):
        return q
    x = log(q[0])-log(q[1])+shift
    small = exp(-abs(x))
    pair = (1/(1+small), small/(1+small))
    return pair if x >= 0 else pair[::-1]


def _log_adjustment(qs, ps, ws):
    # Solve only on the non-deterministic groups. Finite log loss forces
    # deterministic predictions to agree with their entire group.
    free = [i for i, q in enumerate(qs) if min(q)]
    if not free:
        return qs, 0.0
    totals = _mean([ps[i] for i in free], [ws[i] for i in free])
    if min(totals) == 0:
        j = int(totals[1] == 0)
        limit = (float(j), float(1-j))
        return [limit if min(q) else q for q in qs], None
    # Every positive binary64 probability has |logit| < 746.
    lo, hi = -1600., 1600.
    for _ in range(80):
        mid = (lo+hi)/2
        # Compute the residual before summation. Subtracting two nearly
        # unit means would erase any bias in a very small upper tail.
        error = fsum(ws[i]*_difference(_tilt(qs[i], mid), ps[i]) for i in free)
        if error == 0:
            break
        if error < 0:
            lo = mid
        else:
            hi = mid
    return [_tilt(q, mid) for q in qs], mid


def _difference(p, q):
    return p[0]-q[0] if min(p[0], q[0]) <= .5 else q[1]-p[1]


def _post_log(p, r, q, shift):
    if shift is None or min(r) >= 1e-300 or not min(q):
        return _regret(log_loss, p, r)
    # A finite logit can round to a deterministic probability. Evaluate
    # cross-entropy in log space instead of taking the log of rounded zero.
    x = log(q[0])-log(q[1])+shift
    risk = log1p(exp(-abs(x))) + p[0]*max(-x, 0.) + p[1]*max(x, 0.)
    return risk - _risk(log_loss, p, p)


def _split(loss, ps, qs, ws):
    if loss is brier:
        errors = [_difference(p, q) for p, q in zip(ps, qs)]
        bias = fsum(w*x for w, x in zip(ws, errors))
        return bias*bias, fsum(w*(x-bias)**2 for w, x in zip(ws, errors))
    adjusted, shift = _log_adjustment(qs, ps, ws)
    first = fsum(w*_regret(loss, r, q) for w, r, q in zip(ws, adjusted, qs))
    second = fsum(w*_post_log(p, r, q, shift) for w, p, r, q in zip(ws, ps, adjusted, qs))
    return first, second


def _group_data(forecasts, targets, sample_weight, empirical):
    missing = object()
    grouped = {}
    k = None
    rows = (forecasts, targets) if sample_weight is None else (forecasts, targets, sample_weight)
    for row in zip_longest(*rows, fillvalue=missing):
        if any(x is missing for x in row):
            raise ValueError("forecasts, targets and sample weights must align")
        q = _Mass(row[0])
        if k is None:
            k = len(q.row)
        if len(q.row) != k:
            raise ValueError("inconsistent forecast lengths")
        if empirical:
            y = _index(row[1], k)
            p = _Mass([int(j == y) for j in range(k)])
        else:
            p = _Mass(row[1])
            if len(p.row) != k:
                raise ValueError("conditional law and forecast lengths differ")
        w = 1. if len(row) == 2 else _number(row[2])
        if w:
            grouped.setdefault(q.row, []).append((p, w))
    if not grouped:
        raise ValueError("need at least one positive-weight observation")
    reports, batches, sizes = [], [], []
    for key, batch in grouped.items():
        reports.append(_Mass(key))
        sizes.append(fsum(w for _, w in batch))
        batches.append(batch)
    total = fsum(sizes)
    normalized = [w/total for w in sizes]
    if not min(normalized):
        raise ValueError("sample weights span too large a numerical range")
    return k, reports, batches, normalized


def _decompose(forecasts, targets, rule, sample_weight, empirical):
    k, reports, batches, ws = _group_data(forecasts, targets, sample_weight, empirical)
    totals = [[] for _ in range(9)]
    split = True
    for a, b, flip, weight, loss in rule._terms(k):
        split = split and (loss is brier or loss is log_loss)
        qs = [_oriented(q, a, b, flip) for q in reports]
        ps = []
        grouping, irreducible = [], []
        for batch, group_weight in zip(batches, ws):
            truth = [_oriented(p, a, b, flip) for p, _ in batch]
            weights = [w for _, w in batch]
            avg = _mean(truth, weights)
            ps.append(avg)
            if not empirical:
                size = fsum(weights)
                for p, w in zip(truth, weights):
                    grouping.append(group_weight*(w/size)*_regret(loss, p, avg))
                    irreducible.append(group_weight*(w/size)*_risk(loss, p, p))
        base = _mean(ps, ws)
        actual = fsum(w*_risk(loss, p, q) for w, p, q in zip(ws, ps, qs))
        uncertainty = _risk(loss, base, base)
        resolution = fsum(w*_regret(loss, p, base) for w, p in zip(ws, ps))
        reliability = fsum(w*_regret(loss, p, q) for w, p, q in zip(ws, ps, qs))
        refinement = fsum(w*_risk(loss, p, p) for w, p in zip(ws, ps))
        split = split and isfinite(reliability)
        adj, post = _split(loss, ps, qs, ws) if split else (0., 0.)
        values = (actual, uncertainty, resolution, reliability, refinement,
                  adj, post, fsum(grouping), fsum(irreducible))
        for column, x in zip(totals, values):
            column.append(weight*x)
    sums = [fsum(column) for column in totals]
    return Decomposition(*sums[:5], len(reports),
                         *(sums[5:7] if split else (None, None)),
                         *((None, None) if empirical else sums[7:]))


def decompose(forecasts, outcomes, *, rule=OrdinalRule(), sample_weight=None):
    """Empirical decomposition grouping by identical full forecast vectors."""
    return _decompose(forecasts, outcomes, rule, sample_weight, True)


def decompose_population(forecasts, conditional_laws, *, rule=OrdinalRule(),
                         sample_weight=None):
    """Decompose expected loss given the true outcome distribution for each row."""
    return _decompose(forecasts, conditional_laws, rule, sample_weight, False)
