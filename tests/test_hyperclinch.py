from fractions import Fraction as F
import itertools
import math
import unittest

from hyperclinch.core import (
    averaged, clinch, continuous_hyperbolic_top, dist_hyperbolic_grid,
    dist_point, dist_shifted_grid, dist_triangular_grid, dist_two_point,
    dist_uniform_grid, ef_payments, efo, efo_two, envy_violation,
    top_two, welfare,
)

ALL_DISTS = [dist_point, dist_two_point, dist_uniform_grid,
             dist_hyperbolic_grid, dist_shifted_grid, dist_triangular_grid]


class TestClinch(unittest.TestCase):
    def test_two_agent_closed_form(self):
        for v1, v2 in [(8, 2), (3, 3), (5, 1), (2, 2)]:
            for B in [F(1, 4), F(1, 2), F(1), F(3)]:
                for alpha in [F(1, 10), F(1, 2), F(1), F(2), F(3)]:
                    x, _ = clinch((F(v1), F(v2)), alpha * B)
                    self.assertEqual(x[0], top_two(alpha, F(v2), B))
                    self.assertEqual(sum(x), 1)

    def test_zero_budget_discontinuity(self):
        x, _ = clinch((F(8), F(2)), F(0))
        self.assertEqual(x, [F(0), F(0)])
        x, _ = clinch((F(8), F(2)), F(1, 1000))
        self.assertEqual(x, [F(1, 2), F(1, 2)])

    def test_census_feasible_budget_ir(self):
        for n in (2, 3, 4):
            for vals in itertools.combinations_with_replacement(
                    [F(1), F(2), F(3), F(5), F(8)], n):
                values = tuple(reversed(vals))
                for B in [F(1, 4), F(1, 2), F(1), F(2)]:
                    for alpha in [F(1, 4), F(1), F(5, 2)]:
                        x, pay = clinch(values, alpha * B)
                        self.assertLessEqual(sum(x), 1)
                        self.assertTrue(all(F(0) <= xi <= 1 for xi in x))
                        self.assertTrue(all(x[i] >= x[i + 1]
                                            for i in range(n - 1)))
                        for i in range(n):
                            self.assertLessEqual(pay[i],
                                                 float(alpha * B) + 1e-9)
                            self.assertLessEqual(
                                pay[i], float(values[i] * x[i]) + 1e-9)

    def test_two_agent_envy_free(self):
        for v1, v2 in [(8, 2), (3, 3), (5, 1)]:
            for B in [F(1, 4), F(1), F(4)]:
                x, pay = clinch((F(v1), F(v2)), B)
                self.assertLessEqual(envy_violation((F(v1), F(v2)), x, pay),
                                     1e-9)

    def test_ef_payments_formula(self):
        values = (F(8), F(4), F(2))
        x = [F(1, 2), F(1, 2), F(0)]
        self.assertEqual(ef_payments(values, x), [F(1), F(1), F(0)])


class TestEFO(unittest.TestCase):
    def test_two_agent_closed_form(self):
        for v1, v2 in [(13, 1), (8, 2), (3, 3), (5, 5)]:
            for B in [F(1, 4), F(1, 2), F(1), F(2), F(9)]:
                w, x, p = efo((F(v1), F(v2)), B)
                if v1 > v2:  # equal values: EFO allocation not unique
                    self.assertEqual(x[0], efo_two(F(v2), B))
                self.assertEqual(w, welfare((F(v1), F(v2)), x))
                self.assertTrue(all(pi <= B for pi in p))

    def test_efo_dominates_clinching_welfare(self):
        for n in (3, 4):
            for vals in itertools.combinations_with_replacement(
                    [F(1), F(3), F(8)], n):
                values = tuple(reversed(vals))
                for B in [F(1, 2), F(1), F(2)]:
                    w, _, _ = efo(values, B)
                    x, _ = averaged(values, B, dist_hyperbolic_grid())
                    self.assertLessEqual(welfare(values, x), w)

    def test_position_ctrs(self):
        # CTRs (1, 1/2): full sorted allocation is envy-free feasible
        # when the budget covers EF payments.
        values = (F(8), F(2))
        w, x, _ = efo(values, F(10), ctrs=[F(1), F(1, 2)])
        self.assertEqual(x, [F(1), F(1, 2)])
        self.assertEqual(w, F(9))


class TestDistributions(unittest.TestCase):
    def test_mean_exactly_one(self):
        for make in ALL_DISTS:
            d = make()
            self.assertEqual(sum(w for _, w in d), 1)
            self.assertEqual(sum(a * w for a, w in d), 1)
            self.assertTrue(all(a > 0 for a, _ in d))

    def test_averaged_payment_within_budget(self):
        values = (F(8), F(3), F(1))
        for make in ALL_DISTS:
            _, pay = averaged(values, F(1), make())
            self.assertTrue(all(p <= 1.0 + 1e-9 for p in pay))

    def test_hyperbolic_grid_converges(self):
        approx = sum(w * top_two(a, F(1), F(1, 2))
                     for a, w in dist_hyperbolic_grid(k=48))
        self.assertAlmostEqual(float(approx),
                               continuous_hyperbolic_top(0.5), places=3)

    def test_continuous_density_normalized(self):
        # t -> infinity: clamp(alpha*t, 1/2, 1) -> 1 for alpha > 0
        self.assertAlmostEqual(continuous_hyperbolic_top(1e6), 1.0, places=6)
        # t -> 0: -> 1/2
        self.assertAlmostEqual(continuous_hyperbolic_top(1e-6), 0.5, places=6)

    def test_optimal_two_point_recovers_efo_top(self):
        # Mix alpha=eps (x=1/2) with alpha=1/t (x=1), mean 1: as eps->0
        # the top allocation tends to (1+t)/2, the EFO top allocation.
        for t in [F(1, 4), F(1, 2), F(3, 4)]:
            eps = F(1, 1000)
            hi = 1 / t
            w_hi = (1 - eps) / (hi - eps)
            x = (1 - w_hi) * F(1, 2) + w_hi * F(1)
            self.assertLess(abs(x - (1 + t) / 2), F(1, 100))


if __name__ == "__main__":
    unittest.main()
