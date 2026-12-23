"""Check identities against raw losses and exact independent special cases."""
from math import inf, log, isfinite
from random import Random
import unittest

import proper_scoring_rules as ps


class CalibrationTests(unittest.TestCase):
    def identities(self, d):
        self.assertAlmostEqual(d.loss, d.uncertainty-d.resolution+d.reliability)
        self.assertAlmostEqual(d.loss, d.refinement+d.reliability)
        if d.grouping is not None:
            self.assertAlmostEqual(d.refinement, d.grouping+d.irreducible)
        if d.adjustment is not None:
            self.assertAlmostEqual(d.reliability, d.adjustment+d.post_adjustment)
        for name, v in vars(d).items():
            if name not in ("groups",) and v is not None:
                self.assertGreaterEqual(v, -1e-12)

    def test_binary_hand(self):
        rows = [[.2, .8], [.7, .3]]
        d = ps.decompose(rows, [0, 1], sample_weight=[1, 3])
        self.assertEqual(d.groups, 2)
        self.assertAlmostEqual(d.loss, (.8**2+3*.7**2)/4)
        self.assertAlmostEqual(d.uncertainty, .25*.75)
        self.assertAlmostEqual(d.resolution, d.uncertainty)
        self.assertAlmostEqual(d.adjustment, ((-.8+3*.7)/4)**2)
        self.assertIsNone(d.grouping)
        self.identities(d)

    def test_point_masses(self):
        forecasts = [[1, 0], [0, 1]]
        r = ps.ordinalize(ps.log_loss)
        self.identities(ps.decompose(forecasts, [0, 1], rule=r))
        d = ps.decompose(forecasts, [1, 1], rule=r)
        self.assertEqual(d.loss, inf)
        self.assertEqual(d.reliability, inf)
        self.assertIsNone(d.adjustment)
        d = ps.decompose([[.2, .8], [.6, .4]], [1, 1], rule=r)
        self.assertEqual(d.post_adjustment, 0)
        self.identities(d)

    def test_grouping_known(self):
        d = ps.decompose_population([[.5, .5]]*2, [[.25, .75], [.75, .25]])
        self.assertEqual(d.groups, 1)
        self.assertEqual(d.grouping, .0625)
        self.assertEqual(d.irreducible, .1875)
        self.assertEqual(d.reliability, 0)
        self.identities(d)

    def test_log_odds_adjustment(self):
        # Each truth has exactly twice its report's odds.
        d = ps.decompose_population([[.2, .8], [.5, .5]], [[1/3, 2/3], [2/3, 1/3]],
                                  rule=ps.ordinalize(ps.log_loss))
        self.assertAlmostEqual(d.post_adjustment, 0)
        self.assertAlmostEqual(d.adjustment, d.reliability)
        self.identities(d)

    def test_extreme_log_adjustment(self):
        d = ps.decompose_population([[1e-300, 1], [1, 1e-300]], [[.3, .7], [.99, .01]],
                                  rule=ps.ordinalize(ps.log_loss))
        self.assertTrue(isfinite(d.post_adjustment))
        self.identities(d)

    def test_random(self):
        rng = Random(1729)
        def law():
            a = [rng.random() for _ in range(4)]
            return [x/sum(a) for x in a]
        for loss in (ps.brier, ps.log_loss, ps.poisson_loss, ps.spherical_loss):
            for factory in (ps.ordinalize, ps.all_subranges):
                forecasts = [law() for _ in range(4)]*3
                weights = [rng.randrange(1, 6) for _ in forecasts]
                ys = [rng.randrange(4) for _ in forecasts]
                laws = [law() for _ in forecasts]
                r = factory(loss, weights=lambda i, j:j-i, normalize=True, direction="both")
                for targets, fn in [(ys, ps.decompose), (laws, ps.decompose_population)]:
                    d = fn(forecasts, targets, sample_weight=weights, rule=r)
                    self.assertEqual(d.groups, 4)
                    self.identities(d)
                    raw = 0
                    for w, q, t in zip(weights, forecasts, targets):
                        if isinstance(t, int):
                            raw += w*r(q, t)
                        else:
                            raw += w*sum(p*r(q, i) for i, p in enumerate(t))
                    self.assertAlmostEqual(d.loss, raw/sum(weights))

    def test_input(self):
        for x, y, w in [([], [], None), ([[1, 0]], [], None), ([[1, 0]], [1], []),
                      ([[1, 0]], [0], [0]), ([[1, 0]], [1], [-1]),
                      ([[1, 0], [1, 0, 0]], [1, 2], None)]:
            with self.assertRaises(ValueError):
                ps.decompose(x, y, sample_weight=w)
        with self.assertRaises(ValueError):
            ps.decompose_population([[0, 1]], [[0, 0, 1]])
        d = ps.decompose([[0, 1], [1, 0]], [0, 0], rule=ps.ordinalize(ps.log_loss),
                       sample_weight=[0, 1])
        self.assertEqual(d.loss, 0)

    def test_mixed(self):
        for loss in (ps.brier, ps.spherical_loss):
            rule = ps.ordinalize([loss, ps.log_loss])
            p = [[.2, .2, .6], [.1, .8, .1]]
            d = ps.decompose(p, [0, 2], rule=rule)
            self.identities(d)
            self.assertAlmostEqual(d.loss, (rule(p[0], 0)+rule(p[1], 2))/2)
            self.assertEqual(d.adjustment is None, loss is ps.spherical_loss)

    def test_seeded_tiny_tails(self):
        rng = Random(123)
        def law():
            x = rng.choice([1e-300, 5e-324, 1e-15, rng.random(), .5, 1e-40, 1e-230])
            return rng.choice([[1-x, x], [x, 1-x]])

        rule = ps.ordinalize(ps.log_loss)
        for _ in range(1200):
            q = [law() for _ in range(4)]
            p = [law() for _ in range(4)]
            d = ps.decompose_population(q, p, rule=rule)
            self.assertTrue(all(isfinite(v) for v in vars(d).values()))
            self.identities(d)
            self.assertAlmostEqual(d.reliability, d.adjustment+d.post_adjustment,
                                   delta=5e-10)

    def test_independent_log_split(self):
        # For equal group sizes and p1+p2=1 the adjusted odds multiply
        # to one. Original odds 1/4 and 1 imply a factor of 2 exactly.
        def kl(p, q):
            return p*log(p/q) + (1-p)*log((1-p)/(1-q))

        d = ps.decompose_population([[.2, .8], [.5, .5]], [[.9, .1], [.1, .9]],
                                    rule=ps.ordinalize(ps.log_loss))
        self.assertAlmostEqual(d.adjustment, (kl(1/3, .2)+kl(2/3, .5))/2, places=14)
        self.assertAlmostEqual(d.post_adjustment, (kl(.9, 1/3)+kl(.1, 2/3))/2, places=14)
        self.assertAlmostEqual(d.resolution, kl(.9, .5), places=14)
        self.assertAlmostEqual(d.uncertainty, log(2), places=14)
        self.identities(d)
