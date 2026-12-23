"""Proper scoring rules for finite ordered outcomes, indexed from zero."""
from math import fsum
from .core import (
    OrdinalRule, all_subranges, bregman, brier, log_loss, ordinalize,
    poisson_loss, spherical_loss,
)
from .calibration import Decomposition, decompose, decompose_population

__all__ = [
    "OrdinalRule", "ordinalize", "all_subranges", "brier", "log_loss",
    "poisson_loss", "spherical_loss", "bregman", "rps", "ranked_log_loss",
    "cumulative_kl", "cumulative_residual_kl", "paired_kl", "cumulative_jeffreys",
    "Decomposition", "decompose", "decompose_population",
]


def rps(forecast, outcome, *, weights=None, normalize=False):
    """Summed or weight-averaged ranked probability score."""
    return ordinalize(brier, weights=weights, normalize=normalize)(forecast, outcome)


def ranked_log_loss(forecast, outcome, *, weights=None, normalize=False):
    """Summed or weight-averaged threshold log loss in nats."""
    return ordinalize(log_loss, weights=weights, normalize=normalize)(forecast, outcome)


def cumulative_kl(truth, forecast, *, weights=None):
    """One-sided cumulative KL including the linear correction."""
    return ordinalize(poisson_loss, weights=weights).regret(truth, forecast)


def cumulative_residual_kl(truth, forecast, *, weights=None):
    """One-sided survival KL including the linear correction."""
    return ordinalize(poisson_loss, weights=weights, direction="upper").regret(truth, forecast)


def paired_kl(truth, forecast, *, weights=None):
    """Sum of binary KL divergences. This is ranked log regret."""
    return ordinalize(log_loss, weights=weights).regret(truth, forecast)


def cumulative_jeffreys(truth, forecast, *, weights=None):
    """Sum of paired KL in both argument orders, without a factor of 1/2."""
    p, q = tuple(truth), tuple(forecast)
    rule = ordinalize(log_loss, weights=weights)
    return fsum([rule.regret(p, q), rule.regret(q, p)])
