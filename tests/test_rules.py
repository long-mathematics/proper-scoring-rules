"""Independent checks from outcome enumeration, not the production CDF routines."""
from fractions import Fraction as F
from itertools import combinations, product
from math import inf, isclose, log, sqrt
import unittest

import proper_scoring_rules as ps


def laws(n, k):
    for cuts in combinations(range(1, n), k-1):
        yield tuple(F(b-a, n) for a, b in zip((0,)+cuts, cuts+(n,)))


def reference(q, y, binary, ranges=False):
    k = len(q)
    events = (combinations(range(k+1), 2) if ranges
              else ((0, j) for j in range(1, k)))
    return sum(binary(sum(q[i:j]), int(i <= y < j)) for i, j in events)


def square(p, z):
    return (p-z)**2


class ScoreTests(unittest.TestCase):
    def test_match(self):
        for row, bs, ll in [([.4, .1, .5], .61, -log(.2)), ([.3, .6, .1], .5, -log(.27))]:
            self.assertAlmostEqual(ps.rps(row, 0), bs)
            self.assertAlmostEqual(ps.rps(row, 0, normalize=True), bs/2)
            self.assertAlmostEqual(ps.ranked_log_loss(row, 0), ll)

    def test_exact_direct_intervals(self):
        for k in range(2, 6):
            for q in laws(8, k):
                for y in range(k):
                    exact = reference(q, y, square, True)
                    for direction in ("lower", "upper", "both"):
                        rule = ps.all_subranges(direction=direction)
                        self.assertAlmostEqual(rule(q, y), float(exact))
                    self.assertAlmostEqual(ps.all_subranges(normalize=True)(q, y),
                                           float(exact)*2/(k*(k+1)))
                    self.assertAlmostEqual(ps.rps(q, y), float(reference(q, y, square)))

    def test_interval_regret(self):
        rule = ps.all_subranges()
        for p, q in product(laws(7, 3), repeat=2):
            exact = sum((sum(p[i:j])-sum(q[i:j]))**2
                        for i, j in combinations(range(4), 2))
            self.assertAlmostEqual(rule.regret(p, q), float(exact))
            self.assertAlmostEqual(ps.all_subranges(normalize=True).regret(p, q),
                                   float(exact)/6)

    def test_strict_on_grid(self):
        for fn in (ps.brier, ps.log_loss, ps.spherical_loss, ps.poisson_loss,
                   ps.bregman(lambda x:x**3, lambda x:3*x*x)):
            for factory in (ps.ordinalize, ps.all_subranges):
                rule = factory(fn)
                for p, q in product(laws(6, 3), repeat=2):
                    d = sum(float(w)*(rule(q, y)-rule(p, y)) for y, w in enumerate(p))
                    self.assertAlmostEqual(rule.regret(p, q), d)
                    self.assertAlmostEqual(rule.expected_loss(p, q)-rule.entropy(p), d)
                    self.assertEqual(d > 0, p != q)

    def test_custom_loss_and_reversal(self):
        p = [.1, .2, .5, .2]
        custom = ps.bregman(lambda x:x*x, lambda x:2*x)
        spherical = lambda x, z: 1-(x if z else 1-x)/sqrt(x*x+(1-x)**2)
        for y in range(len(p)):
            self.assertAlmostEqual(ps.ordinalize(custom)(p, y), ps.rps(p, y))
            self.assertAlmostEqual(ps.ordinalize(spherical)(p, y),
                                   ps.ordinalize(ps.spherical_loss)(p, y))
            a, b, c = [ps.ordinalize(ps.poisson_loss, direction=d)(p, y)
                   for d in ("lower", "upper", "both")]
            self.assertAlmostEqual((a+b)/2, c)
            self.assertAlmostEqual(b, ps.ordinalize(ps.poisson_loss)(p[::-1], 3-y))
            self.assertAlmostEqual(ps.ranked_log_loss(p, y)+3, a+b)

    def test_weight_conventions(self):
        p = [.2, .4, .4]
        self.assertAlmostEqual(ps.rps(p, 0, weights=(3, 1)), 3*.8**2+.4**2)
        self.assertAlmostEqual(ps.rps(p, 0, weights=(3, 1), normalize=True), .52)
        rule = ps.all_subranges(weights=lambda i, j: int(j-i == 1))
        self.assertAlmostEqual(rule(p, 0), .8**2+2*.4**2)
        self.assertAlmostEqual(rule(p, 0), ps.all_subranges(weights=[1, 0, 0, 1, 0, 1])(p, 0))
        self.assertEqual(ps.ordinalize(weights=[1, 0]).regret(p, [.2, .3, .5]), 0)
        self.assertEqual(ps.ranked_log_loss([1, 0, 0], 2, weights=[0, 1]), inf)
        self.assertEqual(ps.ranked_log_loss([0, 1, 0], 0, weights=[0, 1]), 0)
        self.assertAlmostEqual(ps.ordinalize(weights=iter([1, 2]))(p, 0), .96)

    def test_kl_from_definition(self):
        for p, q in product(laws(8, 3), repeat=2):
            def term(x, y):
                return float(x)*log(x/y)+float(y-x)
            lower = sum(term(sum(p[:i]), sum(q[:i])) for i in (1, 2))
            upper = sum(term(sum(p[i:]), sum(q[i:])) for i in (1, 2))
            self.assertAlmostEqual(ps.cumulative_kl(p, q), lower)
            self.assertAlmostEqual(ps.cumulative_residual_kl(p, q), upper)
            self.assertAlmostEqual(ps.paired_kl(p, q), lower+upper)
            self.assertAlmostEqual(ps.cumulative_jeffreys(iter(p), iter(q)),
                                   lower+upper+ps.paired_kl(q, p))

    def test_zeros_and_tiny_tails(self):
        self.assertEqual(ps.paired_kl([0, 1], [1, 0]), inf)
        self.assertEqual(ps.paired_kl([0, 1], [0, 1]), 0)
        self.assertEqual(ps.ordinalize(ps.log_loss).entropy([0, 1, 0]), 0)
        self.assertAlmostEqual(ps.cumulative_kl([0, 1], [.3, .7]), .3)
        self.assertEqual(ps.log_loss(0, 1), inf)
        self.assertEqual(ps.poisson_loss(0, 0), 0)
        for x in (1e-20, 1e-200, 5e-324):
            self.assertAlmostEqual(ps.ranked_log_loss([1, x], 1), -log(x))
            self.assertEqual(ps.ranked_log_loss([1, x], 0), x)
            self.assertTrue(isclose(ps.paired_kl([1, 0], [1, x]), x, rel_tol=1e-14))
            middle = ps.all_subranges(ps.log_loss, weights=lambda a, b:int((a, b) == (1, 2)))
            self.assertAlmostEqual(middle([.5, x, .5], 1), -log(x))
        self.assertGreater(ps.paired_kl([.5, .5], [.5+1e-12, .5-1e-12]), 0)
        self.assertGreater(ps.cumulative_kl([1, 1e-20], [1, 2e-20]), 0)
        self.assertAlmostEqual(ps.paired_kl([0, 1], [1, 5e-324]), -log(5e-324))

    def test_invalid(self):
        for row in ([], [1], [.4, .4], [.1, -.1, 1], [1.01, 0], [inf, 0], [float("nan"), 1]):
            with self.assertRaises(ValueError):
                ps.rps(row, 0)
        for y in (-1, 2, .5, True):
            with self.assertRaises(ValueError):
                ps.rps([.4, .6], y)
        for w in ([1, 1], [0], [-1], [inf], lambda i, j:-2):
            with self.assertRaises(ValueError):
                ps.ordinalize(weights=w)([.1, .9], 1)
        with self.assertRaises(ValueError):
            ps.ordinalize(direction="sideways")
        with self.assertRaises(ValueError):
            ps.paired_kl([.4, .6], [1, 0, 0])
        with self.assertRaises(ValueError):
            ps.ordinalize(lambda p, z:float("nan"))([0, 1], 1)

    def test_mixed_cuts(self):
        q = [.2, .5, .3]
        p = [.1, .6, .3]
        rule = ps.ordinalize([ps.brier, ps.log_loss], weights=[2, 3])
        self.assertAlmostEqual(rule(q, 1), 2*.2**2 - 3*log(.7))
        self.assertAlmostEqual(rule.regret(p, q), .02)
        self.assertAlmostEqual(rule.expected_loss(p, q), rule.entropy(p) + .02)
        with self.assertRaises(ValueError):
            ps.ordinalize([ps.brier])(q, 0)
        with self.assertRaises(ValueError):
            ps.ordinalize(weights=[5e-324, 2], normalize=True)(q, 1)

    def test_identification_against_finite_perturbations(self):
        self.assertTrue(ps.ordinalize().identifies(4))
        self.assertFalse(ps.ordinalize(weights=[1, 0, 1]).identifies(4))
        # A disconnected component admits a witness whose cumulative
        # error is 1 on that component and 0 outside it.
        for k in (2, 3, 4):
            events = list(combinations(range(k+1), 2))
            witnesses = []
            for bits in product((0, 1), repeat=k-1):
                if any(bits):
                    errors = (0,) + bits + (0,)
                    masses = [b-a for a, b in zip(errors, errors[1:])]
                    witnesses.append([sum(masses[i:j]) for i, j in events])
            for weights in product((0, 1), repeat=len(events)):
                detected = all(any(w*d for w, d in zip(weights, v)) for v in witnesses)
                self.assertEqual(ps.all_subranges(weights=weights).identifies(k), detected)

    def test_river_levels(self):
        q = [.10, .25, .35, .20, .10]
        self.assertAlmostEqual(ps.rps(q, 2), .2325)
        self.assertAlmostEqual(ps.ranked_log_loss(q, 2), -log(.90*.65*.70*.90))

    def test_close_kl_high_precision(self):
        from decimal import Decimal, localcontext

        with localcontext() as ctx:
            ctx.prec = 90
            for n in (8, 12, 20, 30, 40, 50):
                u = Decimal('0.5')
                v = u + Decimal(2)**(-n)
                a = u*(u/v).ln() - u + v
                b = u*(u/(1-v)).ln() - u + 1 - v
                p, q = [u, u], [v, 1-v]
                self.assertTrue(isclose(ps.cumulative_kl(p, q), float(a), rel_tol=1e-14))
                self.assertTrue(isclose(ps.paired_kl(p, q), float(a+b), rel_tol=1e-14))

    def test_close_spherical(self):
        x = 2**-35
        rule = ps.ordinalize(ps.spherical_loss)
        regret = rule.regret([.5, .5], [.5+x, .5-x])
        self.assertTrue(isclose(regret, sqrt(2)*x*x, rel_tol=1e-14))
        self.assertTrue(isclose(rule([1, 1e-20], 0), 5e-41, rel_tol=1e-14))
