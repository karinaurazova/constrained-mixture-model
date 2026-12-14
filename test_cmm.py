"""Контрольные пределы объёмной кинетики, напряжений и обратной связи."""

from dataclasses import replace
import unittest

import numpy as np

from cmm import Fiber, simulate


COLLAGEN = Fiber(0.75, 1.05, 1.0, 1.0, 1.0, 0.01)
ELASTIN = Fiber(0.05, 1.10, 50.0, 1.0, 1.0)


class MixtureTests(unittest.TestCase):
    def test_constant_protocol_and_balanced_turnover(self):
        time = np.linspace(0, 10, 61)
        stretch = np.full(time.shape, 1.05)
        answer = simulate(time, stretch, COLLAGEN, ELASTIN, matrix_stiffness=10)
        np.testing.assert_allclose(answer.total_volume, 1, atol=1e-14)
        np.testing.assert_allclose(answer.total_stress, answer.total_stress[0], atol=1e-13)
        np.testing.assert_allclose(answer.matrix_stress, 0.6004761904761908, atol=1e-14)

    def test_zero_removal_and_pure_production(self):
        time = np.array([0, 0.12, 0.54, 1.0])
        collagen = replace(COLLAGEN, removal_rate=0)
        answer = simulate(time, np.ones_like(time), collagen, ELASTIN, matrix_stiffness=10)
        np.testing.assert_allclose(answer.collagen_volume, 0.75 * (1 + time), atol=1e-14)

    def test_old_fiber_uses_current_volume_and_inverse_growth(self):
        time = np.array([0, 1.0])
        collagen = replace(COLLAGEN, production_rate=0, removal_rate=0.5)
        answer = simulate(time, np.ones_like(time), collagen, ELASTIN, matrix_stiffness=10)
        volume = 0.75 * np.exp(-0.5)
        elastic = 1.05 / (volume / 0.75)**(1 / 3)
        strain = elastic**2 - 1
        intrinsic = 4 * elastic**2 * strain * np.exp(collagen.alpha * strain**2)
        self.assertAlmostEqual(answer.collagen_stress[-1], volume / (volume + 0.25) * intrinsic)

    def test_load_step_distinguishes_existing_and_new_fibers(self):
        time = np.array([0, 0.2, 1.0])
        stretch = np.full(time.shape, 1.1)
        after = simulate(time, stretch, COLLAGEN, ELASTIN, matrix_stiffness=10)
        before = simulate(time, stretch, COLLAGEN, ELASTIN, matrix_stiffness=10,
                          initial_stretch_ratio=1.1)
        np.testing.assert_allclose(
            before.collagen_stress - after.collagen_stress,
            (before.collagen_stress[0] - after.collagen_stress[0]) * np.exp(-time),
        )

    def test_zero_gain_keeps_proportional_source(self):
        collagen = replace(COLLAGEN, removal_rate=0.5)
        errors = []
        for intervals in (10, 20, 40):
            time = np.linspace(0, 2, intervals + 1)
            answer = simulate(time, np.ones_like(time), collagen, ELASTIN,
                              matrix_stiffness=10, feedback_gain=0.0)
            np.testing.assert_allclose(answer.collagen_production, answer.collagen_volume, atol=1e-9)
            errors.append(abs(answer.collagen_volume[-1] - 0.75 * np.exp(1)))
        self.assertGreater(errors[0] / errors[1], 3.9)
        self.assertGreater(errors[1] / errors[2], 3.9)

    def test_zero_production_does_not_freeze_initial_fibers_with_feedback(self):
        time = np.array([0, 0.1, 0.4, 1.0])
        collagen = replace(COLLAGEN, production_rate=0, removal_rate=0.5)
        answer = simulate(time, np.ones_like(time), collagen, ELASTIN,
                          matrix_stiffness=10, feedback_gain=0.04)
        np.testing.assert_allclose(answer.collagen_volume, 0.75 * np.exp(-0.5 * time))
        np.testing.assert_array_equal(answer.collagen_production, 0)

    def test_feedback_history_and_scenarios_are_independent(self):
        time = np.linspace(0, 2, 101)
        stretch = 1.1 * (1 + 0.2 * np.sin(np.pi * time)**2)
        answer = simulate(time, stretch, COLLAGEN, ELASTIN, matrix_stiffness=10, feedback_gain=0.04)
        untouched = answer.total_stress.copy()
        second = simulate(time, stretch, replace(COLLAGEN, removal_rate=1.5),
                          ELASTIN, matrix_stiffness=10, feedback_gain=0.04)
        current_source = answer.collagen_volume * (
            1 + 0.04 * (answer.collagen_stress / answer.collagen_stress[0] - 1)
        )
        np.testing.assert_allclose(answer.collagen_production, current_source, rtol=2e-10)
        np.testing.assert_array_equal(answer.total_stress, untouched)
        self.assertGreater(np.ptp(answer.matrix_stress), 0.1)
        self.assertGreater(np.ptp(answer.elastin_stress), 0.1)
        self.assertFalse(np.allclose(second.total_stress, untouched))

    def test_zero_stress_target_rejected_for_positive_gain(self):
        with self.assertRaisesRegex(ValueError, "начальное напряжение"):
            simulate([0, 1], [1, 1], replace(COLLAGEN, prestretch=1), ELASTIN,
                     matrix_stiffness=10, feedback_gain=0.04)


if __name__ == "__main__":
    unittest.main()
