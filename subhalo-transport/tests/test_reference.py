"""Analytical and statistical checks of the independent reference solvers."""

import unittest

import numpy as np

from subhalo_transport.reference import evolve_rk4, recommended_rk4_steps, sample_trajectories


class TestRK4Reference(unittest.TestCase):
    def test_advection_direction_and_accuracy(self):
        u = np.linspace(-2.0, 2.0, 128, endpoint=False)
        wavenumber = 2.0 * np.pi / 4.0
        f0 = (1.0 + 0.2 * np.cos(wavenumber * u))[None, :]
        drift, duration = 0.4, 1.2
        actual = evolve_rk4(f0, u, [drift], np.zeros((1, 1)), None, duration, 160)
        expected = (1.0 + 0.2 * np.cos(wavenumber * (u + drift * duration)))[None, :]
        np.testing.assert_allclose(actual, expected, atol=2e-11, rtol=0)

    def test_two_hierarchy_release_and_common_drift(self):
        u = np.linspace(-4.0, 4.0, 128, endpoint=False)
        drift, rate, kill, duration = 0.2, 0.7, 0.13, 2.4
        profile = 1.0 + 0.35 * np.cos(2.0 * np.pi * u / 8.0)
        f0 = np.vstack((np.zeros_like(profile), profile))
        generator = np.array([[-kill, rate], [0.0, -kill-rate]])
        actual = evolve_rk4(f0, u, [drift, drift], generator, None, duration, 240)
        moved = 1.0 + 0.35 * np.cos(2.0 * np.pi * (u + drift*duration) / 8.0)
        expected = np.vstack((
            np.exp(-kill*duration) * (1.0-np.exp(-rate*duration)) * moved,
            np.exp(-(kill+rate)*duration) * moved,
        ))
        np.testing.assert_allclose(actual, expected, atol=4e-11, rtol=0)

    def test_constant_source_zero_generator(self):
        u = np.linspace(-3.0, 3.0, 32, endpoint=False)
        f0 = np.ones((2, 32))
        source = np.vstack((np.full(32, 0.3), np.full(32, 0.7)))
        actual = evolve_rk4(f0, u, [0.0, 0.0], np.zeros((2, 2)), source, 4.5, 3)
        np.testing.assert_allclose(actual, f0+4.5*source, atol=2e-15, rtol=0)

    def test_zero_time(self):
        u = np.linspace(-3.0, 3.0, 32, endpoint=False)
        f0 = np.ones((1, 32))
        actual = evolve_rk4(f0, u, [0.2], [[-0.1]], None, 0.0, 1)
        np.testing.assert_array_equal(actual, f0)
        self.assertIsNot(actual, f0)

    def test_recommended_step_count_scales_with_duration(self):
        u = np.linspace(-4.0, 4.0, 128, endpoint=False)
        n1 = recommended_rk4_steps(u, [0.3], [[-0.2]], 1.0)
        n2 = recommended_rk4_steps(u, [0.3], [[-0.2]], 2.0)
        self.assertGreater(n1, 1)
        self.assertIn(n2, (2*n1, 2*n1-1))

    def test_invalid_generator_is_detected(self):
        u = np.linspace(-2.0, 2.0, 16, endpoint=False)
        with self.assertRaisesRegex(ValueError, "column sums"):
            evolve_rk4(np.ones((2, 16)), u, [0.2, 0.1], [[-0.1, 0.5], [0.2, -0.2]], None, 1.0, 20)
        with self.assertRaisesRegex(ValueError, "off-diagonal"):
            evolve_rk4(np.ones((2, 16)), u, [0.2, 0.1], [[-0.1, -0.5], [0.0, -0.2]], None, 1.0, 20)


class TestTrajectoryReference(unittest.TestCase):
    def test_release_fraction_and_state_dependent_mass_loss(self):
        count, duration, rate = 60000, 3.0, 0.6
        a1, a2 = 0.35, 0.08
        generator = np.array([[0.0, rate], [0.0, -rate]])
        u, states, events = sample_trajectories(
            np.zeros(count), np.ones(count, dtype=int), [a1, a2], generator, duration, 1301
        )
        released = states == 0
        expected_fraction = 1.0-np.exp(-rate*duration)
        fraction_error = np.sqrt(expected_fraction*(1-expected_fraction)/count)
        self.assertLess(abs(released.mean()-expected_fraction), 5*fraction_error)
        self.assertEqual(events, int(released.sum()))
        np.testing.assert_allclose(u[states == 1], -a2*duration, atol=1e-15, rtol=0)
        self.assertTrue(np.all(u[released] >= -a1*duration))
        self.assertTrue(np.all(u[released] <= -a2*duration))
        weighted_released = np.exp(u)*released
        expected_moment = rate*(np.exp(-a1*duration)-np.exp(-(a2+rate)*duration))/(a2+rate-a1)
        standard_error = weighted_released.std(ddof=1)/np.sqrt(count)
        self.assertLess(abs(weighted_released.mean()-expected_moment), 5*standard_error)

    def test_killing_and_frozen_coordinate(self):
        count, duration, kill, drift = 60000, 2.0, 0.3, 0.2
        u, states, events = sample_trajectories(
            np.zeros(count), np.zeros(count, dtype=int), [drift], [[-kill]], duration, 2402
        )
        alive = states >= 0
        expected_fraction = np.exp(-kill*duration)
        standard_error = np.sqrt(expected_fraction*(1-expected_fraction)/count)
        self.assertLess(abs(alive.mean()-expected_fraction), 5*standard_error)
        self.assertEqual(events, int((~alive).sum()))
        np.testing.assert_allclose(u[alive], -drift*duration, atol=1e-15, rtol=0)
        self.assertTrue(np.all(u[~alive] >= -drift*duration))
        self.assertTrue(np.all(u[~alive] <= 0.0))

    def test_zero_exit_rates_and_initial_absorption(self):
        u0 = np.array([0.0, 1.0, 2.0])
        states0 = np.array([0, 1, -1])
        u, states, events = sample_trajectories(u0, states0, [0.2, 0.4], np.zeros((2, 2)), 3.0, 3)
        np.testing.assert_allclose(u, [-0.6, -0.2, 2.0], atol=1e-15, rtol=0)
        np.testing.assert_array_equal(states, states0)
        self.assertEqual(events, 0)

    def test_reproducible_random_seed(self):
        args = (np.zeros(1000), np.ones(1000, dtype=int), [0.2, 0.1], [[-0.1, 0.4], [0.0, -0.6]], 2.0, 19)
        first = sample_trajectories(*args)
        second = sample_trajectories(*args)
        np.testing.assert_array_equal(first[0], second[0])
        np.testing.assert_array_equal(first[1], second[1])
        self.assertEqual(first[2], second[2])

    def test_empty_input(self):
        u, states, events = sample_trajectories(np.empty(0), np.empty(0, dtype=int), [0.2], [[0.0]], 2.0, 19)
        self.assertEqual(u.size, 0)
        self.assertEqual(states.size, 0)
        self.assertEqual(events, 0)


if __name__ == "__main__":
    unittest.main()
