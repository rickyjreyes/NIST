"""Synthetic-only checks for shared-level atomic transition covariance.

This checks algebraic covariance, NOT the calibration of real spectral line counts.
Run: python validation/atomic_signatures/shared_level_covariance_check.py
"""
import math
import unittest


def level_incidence(edges, n_levels):
    """Each edge (lower, upper) yields [-1 at lower, +1 at upper]."""
    rows = []
    for lower, upper in edges:
        if lower == upper or min(lower, upper) < 0 or max(lower, upper) >= n_levels:
            raise ValueError("Invalid level indices")
        row = [0.] * n_levels
        row[lower], row[upper] = -1., 1.
        rows.append(row)
    return rows


def covariance_of_transitions(edges, level_cov, line_cov=None):
    """B Sigma_E B^T + Sigma_epsilon, with arbitrary symmetric level covariance."""
    n = len(level_cov)
    if n == 0 or any(len(row) != n for row in level_cov):
        raise ValueError("Level covariance must be square")
    incidence = level_incidence(edges, n)
    count = len(incidence)
    if line_cov is not None and (len(line_cov) != count or
                                 any(len(row) != count for row in line_cov)):
        raise ValueError("Line covariance must match number of transitions")
    out = [[0.] * count for _ in range(count)]
    for i in range(count):
        for j in range(count):
            out[i][j] = sum(incidence[i][u] * level_cov[u][v] * incidence[j][v]
                            for u in range(n) for v in range(n))
            if line_cov is not None:
                out[i][j] += line_cov[i][j]
    return out


def covariance_of_log_wavenumbers(wavenumbers, frequency_cov):
    """First-order delta approximation, valid for small perturbations at nu>0."""
    if any(v <= 0 for v in wavenumbers):
        raise ValueError("Log requires positive wavenumbers")
    n = len(wavenumbers)
    if len(frequency_cov) != n or any(len(row) != n for row in frequency_cov):
        raise ValueError("Covariance dimension mismatch")
    return [[frequency_cov[i][j] / (wavenumbers[i] * wavenumbers[j])
             for j in range(n)] for i in range(n)]


def harmonic_sum_and_derivative(log_positions, weights, k):
    """C(k) = sum w exp(i k log(nu)); C'(k) = i sum w ell exp(i k ell)."""
    if len(log_positions) != len(weights):
        raise ValueError("Length mismatch")
    total, derivative = 0j, 0j
    for x, weight in zip(log_positions, weights):
        wave = weight * complex(math.cos(k * x), math.sin(k * x))
        total += wave
        derivative += 1j * x * wave
    return total, derivative


class SharedLevelTests(unittest.TestCase):
    def setUp(self):
        self.edges = [(0, 1), (1, 2), (0, 2)]
        self.eye3 = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]

    def test_shared_level_covariance_and_exact_dependency(self):
        cov = covariance_of_transitions(self.edges, self.eye3)
        self.assertEqual(cov, [[2., -1., 1.], [-1., 2., 1.], [1., 1., 2.]])
        for j in range(3):
            self.assertEqual(cov[2][j], cov[0][j] + cov[1][j])
        self.assertLess(cov[0][1], 0)
        self.assertGreater(cov[0][2], 0)

    def test_log_covariance_delta_approximation(self):
        cov = covariance_of_transitions(self.edges, self.eye3)
        log_cov = covariance_of_log_wavenumbers([1., 2., 3.], cov)
        self.assertAlmostEqual(log_cov[0][1], -.5)
        self.assertAlmostEqual(log_cov[1][2], 1. / 6.)
        self.assertAlmostEqual(log_cov[2][2], 2. / 9.)

    def test_independent_line_noise_adds_only_to_diagonal(self):
        meas = [[.1, 0., 0.], [0., .1, 0.], [0., 0., .1]]
        cov = covariance_of_transitions(self.edges, self.eye3, meas)
        self.assertEqual([cov[i][i] for i in range(3)], [2.1, 2.1, 2.1])
        self.assertEqual(cov[0][1], -1.)

    def test_harmonic_derivative(self):
        xx, weights, k, eps = [.0, .5, 1.3], [1., 2., .5], 31.32653, 1e-5
        _, derivative = harmonic_sum_and_derivative(xx, weights, k)
        plus, _ = harmonic_sum_and_derivative(xx, weights, k + eps)
        minus, _ = harmonic_sum_and_derivative(xx, weights, k - eps)
        self.assertAlmostEqual(((plus - minus) / (2 * eps)).real, derivative.real, places=8)
        self.assertAlmostEqual(((plus - minus) / (2 * eps)).imag, derivative.imag, places=8)


if __name__ == "__main__":
    unittest.main()
