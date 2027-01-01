import warnings

import numpy as np

import itur
from itur import models

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation1623(HermeticTestCase):
    MODEL_VERSIONS = {"itu1623": 1}

    def setUp(self):
        super().setUp()
        self.versions = [0, 1]

    @staticmethod
    def test_all_functions_1623():
        T_tot = 0.224 * 365.25 * 24 * 3600
        D = np.array([1, 10, 30, 60, 120, 180, 300, 600, 900, 1200, 1500, 1800, 2400, 3600])

        z = np.linspace(-2, 2, 100)
        A = 10
        f_B = 0.02
        delta_t = 1
        N_target = 25
        D_target = 60
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
        A_arr = np.array(
            [0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
        )
        el = 38.5
        f = 28

        models.itu1623.fade_duration(D, A, el, f, T_tot)
        models.itu1623.fade_slope(z, A, f_B, delta_t)
        models.itu1623.fade_depth(N_target, D_target, A_arr, PofA, el, f)

    def test_1623(self):
        for version in self.versions:
            models.itu1623.change_version(version)
            self.test_all_functions_1623()
            self.assertEqual(models.itu1623.get_version(), version)

    def test_fade_depth_array_targets(self):
        # Regression test: `fade_depth` used to hand `fsolve` a scalar initial
        # guess while the residual returned one value per element of
        # `D_target`, so any non-scalar target raised `ValueError: The array
        # returned by a function changed size between calls`. Each target pair
        # is now solved independently.
        # Attenuation CDF of the link under analysis, and the elevation and
        # frequency it was measured at (same values as the `fade_depth`
        # docstring example, whose expected answer is 21.6922280 dB)
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
        A_arr = np.array(
            [0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
        )
        el = 38.5
        f = 28

        # The target the scalar reference answer corresponds to: 25 outage
        # events per year, each lasting 60 s
        N_ref, D_ref = 25, 60

        for version in self.versions:
            models.itu1623.change_version(version)

            # Scalar targets keep returning a plain scalar
            scalar = models.itu1623.fade_depth(N_target=N_ref, D_target=D_ref, A=A_arr, PofA=PofA, el=el, f=f)
            self.assertEqual(np.ndim(scalar), 0)
            self.assertAlmostEqual(scalar, 21.6922280, places=5)

            # Arrays are solved element-wise; the entry matching the scalar
            # target must reproduce the scalar answer exactly
            by_duration = models.itu1623.fade_depth(
                N_target=N_ref, D_target=np.array([30, D_ref, 120]), A=A_arr, PofA=PofA, el=el, f=f
            )
            self.assertEqual(by_duration.shape, (3,))
            self.assertAlmostEqual(by_duration[1], scalar, places=10)

            by_intensity = models.itu1623.fade_depth(
                N_target=np.array([10, N_ref, 50]), D_target=D_ref, A=A_arr, PofA=PofA, el=el, f=f
            )
            self.assertEqual(by_intensity.shape, (3,))
            self.assertAlmostEqual(by_intensity[1], scalar, places=10)

            # Both targets broadcast against each other: a column of
            # intensities against a row of durations gives a 2x2 grid
            grid = models.itu1623.fade_depth(
                N_target=np.array([[10], [N_ref]]), D_target=np.array([30, D_ref]), A=A_arr, PofA=PofA, el=el, f=f
            )
            self.assertEqual(grid.shape, (2, 2))
            self.assertAlmostEqual(grid[1, 1], scalar, places=10)

    def test_fade_slope_equations_and_quantities(self):
        models.itu1623.change_version(1)
        A = 10.0
        f_B = 0.02
        delta_t = 2.0
        b = 2.3
        # P.1623-1 Eq. (18) & Eq. (19)
        F_expected = np.sqrt((2 * np.pi**2) / ((1 / f_B**b) + (2 * delta_t) ** b) ** (1 / b))
        sigma_expected = 0.01 * F_expected * A

        z = np.linspace(-20 * sigma_expected, 20 * sigma_expected, 4001)
        p, _P, _P2, sigma_z = models.itu1623.fade_slope(z, A, f_B, delta_t)
        self.assertAlmostEqual(sigma_z, sigma_expected, places=12)

        # Eq. (20) PDF integrates to 1.0 over (-inf, inf)
        integral = np.trapezoid(p, z) if hasattr(np, "trapezoid") else np.trapz(p, z)
        self.assertAlmostEqual(integral, 1.0, places=3)

        # Eq. (20) PDF equals -dP/dz from Eq. (21)
        dz = 1e-6
        _p0, P_plus, _, _ = models.itu1623.fade_slope(0.05 + dz, A, f_B, delta_t)
        _, P_minus, _, _ = models.itu1623.fade_slope(0.05 - dz, A, f_B, delta_t)
        p_mid, P_mid, P2_mid, _ = models.itu1623.fade_slope(0.05, A, f_B, delta_t)
        self.assertAlmostEqual(p_mid, -(P_plus - P_minus) / (2 * dz), places=6)
        self.assertAlmostEqual(P2_mid, 2.0 * P_mid, places=12)

        # Quantity inputs for z (dB/s), A (dB), f_B (Hz), delta_t (s)
        p_q, P_q, P2_q, s_q = models.itu1623.fade_slope(
            0.05 * itur.u.dB / itur.u.s,
            10.0 * itur.u.dB,
            0.02 * itur.u.Hz,
            2.0 * itur.u.s,
        )
        self.assertAlmostEqual(p_q, p_mid, places=12)
        self.assertAlmostEqual(P_q, P_mid, places=12)
        self.assertAlmostEqual(P2_q, P2_mid, places=12)
        self.assertAlmostEqual(s_q, sigma_expected, places=12)

    def test_fade_duration_list_and_quantity_inputs(self):
        models.itu1623.change_version(1)
        D_list = [10, 60, 300]
        T_tot = 3600.0
        p1 = models.itu1623.fade_duration_probability(D_list, 10.0 * itur.u.dB, 30.0 * itur.u.deg, 20.0 * itur.u.GHz)
        f1 = models.itu1623.fade_duration_cummulative_probability(
            D_list, 10.0 * itur.u.dB, 30.0 * itur.u.deg, 20.0 * itur.u.GHz
        )
        n1 = models.itu1623.fade_duration_number_fades(
            D_list, 10.0 * itur.u.dB, 30.0 * itur.u.deg, 20.0 * itur.u.GHz, 1.0 * itur.u.hr
        )
        t1 = models.itu1623.fade_duration_total_exceedance_time(
            [10.0 * itur.u.s, 1.0 * itur.u.min, 5.0 * itur.u.min],
            10.0 * itur.u.dB,
            30.0 * itur.u.deg,
            20.0 * itur.u.GHz,
            1.0 * itur.u.hr,
        )
        t_ref = models.itu1623.fade_duration_total_exceedance_time(np.array(D_list), 10.0, 30.0, 20.0, T_tot)
        self.assertEqual(len(p1), 3)
        self.assertEqual(len(f1), 3)
        self.assertEqual(len(n1), 3)
        np.testing.assert_allclose(t1.value, t_ref.value, rtol=1e-10)
        self.assertEqual(t1.unit, itur.u.s)

    def test_short_duration_fade_depth_brentq_and_zero_attenuation_slope(self):
        models.itu1623.change_version(1)
        # D < 1 s must warn and stay continuous at D = 1 s (no 0.987 cliff)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            p, F, _N, _T = models.itu1623.fade_duration(np.array([0.999999, 1.0]), 10.0, 30.0, 20.0, 1e4)
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))
        self.assertAlmostEqual(p[0], p[1], places=5)
        self.assertAlmostEqual(F[0], F[1], places=5)

        # D <= 0 returns NaN
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            p0, F0, _N0, _T0 = models.itu1623.fade_duration(np.array([0.0, -5.0]), 10.0, 30.0, 20.0, 1e4)
        self.assertTrue(np.all(np.isnan(p0)))
        self.assertTrue(np.all(np.isnan(F0)))

        # fade_depth: Quantity D_target/A/PofA, descending A, tables starting > 1 dB,
        # roots < 1 dB, and unreachable targets
        PofA = np.array([50, 30, 20, 10, 5, 3, 2, 1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
        A_arr = np.array(
            [0.4, 0.6, 0.8, 1.8, 2.70, 3.5, 4.20, 5.7, 7.4, 9, 10.60, 14, 18.3, 22.3, 25.8, 32.6, 40.1, 46.1, 50.8, 58.8]
        )
        ref = models.itu1623.fade_depth(25, 60, A_arr, PofA, 38.5, 28)
        self.assertAlmostEqual(ref, 21.6922280, places=5)

        # Quantity inputs
        qty = models.itu1623.fade_depth(
            25, 1.0 * itur.u.min, A_arr * itur.u.dB, PofA * itur.u.pct, 38.5 * itur.u.deg, 28.0 * itur.u.GHz
        )
        self.assertAlmostEqual(qty, ref, places=8)

        # Descending A order
        desc = models.itu1623.fade_depth(25, 60, A_arr[::-1], PofA[::-1], 38.5, 28)
        self.assertAlmostEqual(desc, ref, places=8)

        # Table starting > 1 dB
        sliced = models.itu1623.fade_depth(25, 60, A_arr[7:], PofA[7:], 38.5, 28)
        self.assertAlmostEqual(sliced, ref, places=8)

        # Root < 1 dB (previously failed silently returning 1.0)
        p_06 = 10 ** np.interp(0.6, A_arr, np.log10(PofA))
        T_06 = (p_06 / 100.0) * 365.25 * 86400.0
        _, _, N_06, _ = models.itu1623.fade_duration(60.0, 0.6, 38.5, 28, T_06)
        root_low = models.itu1623.fade_depth(float(N_06), 60.0, A_arr, PofA, 38.5, 28)
        self.assertAlmostEqual(root_low, 0.6, places=8)

        # Unreachable target returns NaN with RuntimeWarning
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            unreach = models.itu1623.fade_depth(1e9, 60.0, A_arr, PofA, 38.5, 28)
            self.assertTrue(np.isnan(unreach))
            self.assertTrue(any(issubclass(x.category, RuntimeWarning) for x in w))

        # fade_slope at A = 0.0 dB returns Dirac delta limit (no NaN)
        p_z, P_z, P2_z, s_z = models.itu1623.fade_slope(np.array([-0.1, 0.0, 0.1]), 0.0, 0.02, 2.0)
        self.assertEqual(s_z, 0.0)
        np.testing.assert_array_equal(p_z, np.array([0.0, np.inf, 0.0]))
        np.testing.assert_array_equal(P_z, np.array([1.0, 0.5, 0.0]))
        np.testing.assert_array_equal(P2_z, np.array([0.0, 1.0, 0.0]))

        # Qfunc must not underflow to 0 at z = 10
        self.assertGreater(models.itu1623.Qfunc(10.0), 0.0)

    def test_fade_duration_warnings_scalar_zero_slope_and_boundary_fade_depth(self):
        models.itu1623.change_version(1)
        # Out-of-range frequency (< 10 or > 50 GHz) and elevation (< 5 or > 60 deg)
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            models.itu1623.fade_duration(10.0, 5.0, 70.0, 5.0, 1e4)
            msgs = [str(x.message) for x in w]
            self.assertTrue(any("10-50GHz" in m for m in msgs))
            self.assertTrue(any("5-60deg" in m for m in msgs))

        # Scalar z with A = 0.0 dB returns Python floats
        p_s, P_s, P2_s, s_s = models.itu1623.fade_slope(0.0, 0.0, 0.02, 2.0)
        self.assertTrue(np.isposinf(p_s))
        self.assertEqual(P_s, 0.5)
        self.assertEqual(P2_s, 1.0)
        self.assertEqual(s_s, 0.0)

        # Boundary roots at a_lo and a_hi in fade_depth
        PofA = np.array([10.0, 1.0, 0.1])
        A_arr = np.array([2.0, 10.0, 25.0])
        _, _, N_lo, _ = models.itu1623.fade_duration(60.0, 2.0, 38.5, 28.0, (10.0 / 100.0) * 365.25 * 86400.0)
        _, _, N_hi, _ = models.itu1623.fade_duration(60.0, 25.0, 38.5, 28.0, (0.1 / 100.0) * 365.25 * 86400.0)
        self.assertAlmostEqual(
            models.itu1623.fade_depth(float(N_lo), 60.0, A_arr, PofA, 38.5, 28.0),
            2.0,
            places=8,
        )
        self.assertAlmostEqual(
            models.itu1623.fade_depth(float(N_hi), 60.0, A_arr, PofA, 38.5, 28.0),
            25.0,
            places=8,
        )
