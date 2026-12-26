import warnings

import numpy as np
import pytest
from astropy import units as u

from itur import models
from itur.models import itu841

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation841(HermeticTestCase):
    MODEL_VERSIONS = {"itu841": 7}

    def setUp(self):
        super().setUp()
        self.versions = list(range(8))

    @staticmethod
    def test_all_functions_841():
        Q_1, beta = models.itu841.get_parameters("global", "rain_slant")
        models.itu841.conversion_factor(0.1, Q_1=Q_1, beta=beta)
        models.itu841.annual_to_worst_month(0.1, Q_1=Q_1, beta=beta)
        models.itu841.worst_month_to_annual(0.5, Q_1=Q_1, beta=beta)

    def test_841(self):
        for version in self.versions:
            models.itu841.change_version(version)
            self.test_all_functions_841()
            self.assertEqual(models.itu841.get_version(), version)

    def test_conversion_factor_all_regimes_and_continuity(self):
        Q_1, beta = 2.85, 0.13
        p_0 = (Q_1 / 12.0) ** (1.0 / beta)
        Q_3 = Q_1 * (3.0 ** (-beta))

        # Branch 1 (p <= p_0): Q = 12
        self.assertAlmostEqual(models.itu841.conversion_factor(0.0).value, 12.0, places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(p_0).value, 12.0, places=12)
        # Branch 2 (p_0 < p <= 3): Q = Q_1 * p^(-beta)
        self.assertAlmostEqual(models.itu841.conversion_factor(1.0).value, Q_1, places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(3.0).value, Q_3, places=12)
        # Branch 3 (3 < p <= 30): Q = Q_3
        self.assertAlmostEqual(models.itu841.conversion_factor(15.0).value, Q_3, places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(30.0).value, Q_3, places=12)
        # Branch 4 (30 < p <= 100): approaches Q = 1 at p = 100%
        self.assertAlmostEqual(models.itu841.conversion_factor(100.0).value, 1.0, places=12)

        # Continuity across breakpoints
        for bp in (p_0, 3.0, 30.0):
            q_lo = models.itu841.conversion_factor(bp * (1.0 - 1e-9)).value
            q_hi = models.itu841.conversion_factor(bp * (1.0 + 1e-9)).value
            self.assertAlmostEqual(q_lo, q_hi, places=6)

    def test_eqs_7_8_9_cumulative_and_exact_roundtrip(self):
        # Verify P.841-7 Equations (7), (8), and (9)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=2.85, beta=0.13).value, 0.30, places=2)
        Q_trop, b_trop = models.itu841.get_parameters("tropical_temperate_frequent_rain", "rain_rate")
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=Q_trop, beta=b_trop).value, 0.30, places=2)
        Q_dry, b_dry = models.itu841.get_parameters("dry_temperate_polar_desert", "rain_rate")
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=Q_dry, beta=b_dry).value, 0.19, places=2)

        # Exact roundtrip across all 4 piecewise branches (exceedance and cumulative)
        p_vals = np.array([0.0, 1e-6, 1e-4, 0.01, 0.1, 1.0, 3.0, 10.0, 30.0, 50.0, 80.0, 100.0])
        pw = models.itu841.annual_to_worst_month(p_vals)
        p_back = models.itu841.worst_month_to_annual(pw)
        np.testing.assert_allclose(p_back.value, p_vals, atol=1e-11, rtol=1e-11)

        # Cumulative probability conversion (P.841-7 Eqs. 2-3)
        q_vals = 100.0 - p_vals
        qw = models.itu841.annual_to_worst_month(q_vals, cumulative=True)
        np.testing.assert_allclose(qw.value, 100.0 - pw.value, atol=1e-12)
        q_back = models.itu841.worst_month_to_annual(qw, cumulative=True)
        np.testing.assert_allclose(q_back.value, q_vals, atol=1e-11, rtol=1e-11)

        # Table 1 trans-horizon with N_s and high-Q1 region (pw_30 > 100)
        Q_th, b_th = models.itu841.get_parameters("global", "trans_horizon_land", N_s=300.0)
        self.assertAlmostEqual(Q_th, 5.8 - 0.03 * np.exp(4.0), places=12)
        self.assertEqual(b_th, 0.13)

        Q_kg, b_kg = models.itu841.get_parameters("kyrgyzstan_mountainous", "rain_rate")
        pw_kg = models.itu841.annual_to_worst_month(np.array([0.1, 5.0, 25.0]), Q_1=Q_kg, beta=b_kg)
        self.assertEqual(pw_kg[2].value, 100.0)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(pw_kg[0], Q_1=Q_kg, beta=b_kg).value, 0.1, places=10)

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("global", "trans_horizon_land")
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("atlantis", "rain_slant")
        with self.assertRaises(ValueError):
            models.itu841.annual_to_worst_month(-0.1)
        with self.assertRaises(ValueError):
            models.itu841.worst_month_to_annual(101.0)
        with self.assertRaises(ValueError):
            models.itu841.conversion_factor(1.0, Q_1=15.0)
        with self.assertRaises(ValueError):
            models.itu841.conversion_factor(1.0, beta=0.0)

    def test_table_1_russian_federation_rain_rate(self):
        # Verify Table 1 column 3 ("Rain rate") for Russian Federation regions in P.841-7
        expected = {
            "russia_north_european": (4.57, 0.10),
            "russia_central_west_european": (2.38, 0.16),
            "russia_middle_volga_south_ural": (4.27, 0.10),
            "russia_central_steppe_south_european": (2.69, 0.15),
            "russia_west_siberian": (3.72, 0.14),
            "russia_middle_siberian_jakutia": (5.04, 0.11),
            "russia_south_far_east": (3.53, 0.13),
        }
        for region, (q1_exp, beta_exp) in expected.items():
            q1, beta = models.itu841.get_parameters(region, "rain_rate")
            self.assertEqual((q1, beta), (q1_exp, beta_exp))
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(region, "rain_slant")

    def test_version_6_parity_with_7(self):
        # P.841-6 (2019-08) is numerically identical to P.841-7
        p_vals = np.array([0.0, 1e-5, 0.01, 1.0, 3.0, 15.0, 30.0, 60.0, 100.0])
        models.itu841.change_version(7)
        q_v7 = models.itu841.conversion_factor(p_vals).value
        pw_v7 = models.itu841.annual_to_worst_month(p_vals).value
        qw_v7 = models.itu841.annual_to_worst_month(100.0 - p_vals, cumulative=True).value
        th_v7 = models.itu841.get_parameters("global", "trans_horizon_sea", N_s=315.0)

        models.itu841.change_version(6)
        self.assertEqual(models.itu841.get_version(), 6)
        np.testing.assert_allclose(models.itu841.conversion_factor(p_vals).value, q_v7, atol=0.0, rtol=0.0)
        np.testing.assert_allclose(models.itu841.annual_to_worst_month(p_vals).value, pw_v7, atol=0.0, rtol=0.0)
        np.testing.assert_allclose(
            models.itu841.annual_to_worst_month(100.0 - p_vals, cumulative=True).value, qw_v7, atol=0.0, rtol=0.0
        )
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_sea", N_s=315.0), th_v7)
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("global", "trans_horizon_land")

    def test_version_5_trans_horizon_ns_and_parity(self):
        # P.841-5 (2016-09) introduces N_s-dependent global trans-horizon Q_1 and is numerically identical to P.841-6/7
        p_vals = np.array([0.0, 1e-4, 0.1, 1.0, 3.0, 10.0, 30.0, 75.0, 100.0])
        models.itu841.change_version(6)
        q_v6 = models.itu841.conversion_factor(p_vals).value
        pw_v6 = models.itu841.annual_to_worst_month(p_vals).value

        models.itu841.change_version(5)
        self.assertEqual(models.itu841.get_version(), 5)
        np.testing.assert_allclose(models.itu841.conversion_factor(p_vals).value, q_v6, atol=0.0, rtol=0.0)
        np.testing.assert_allclose(models.itu841.annual_to_worst_month(p_vals).value, pw_v6, atol=0.0, rtol=0.0)
        for eff in ("trans_horizon_land", "trans_horizon_sea"):
            q1, beta = models.itu841.get_parameters("global", eff, N_s=300.0)
            self.assertAlmostEqual(q1, 5.8 - 0.03 * np.exp(4.0), places=12)
            self.assertEqual(beta, 0.13)
            with self.assertRaises(ValueError):
                models.itu841.get_parameters("global", eff)

    def test_version_4_constant_trans_horizon_and_table_1(self):
        # P.841-4 (2005-03): constant global trans-horizon (2.85, 0.13); adds global rain-rate subregions, Kyrgyzstan, China
        models.itu841.change_version(4)
        self.assertEqual(models.itu841.get_version(), 4)
        self.assertEqual(len(models.itu841._ITU841_4._table_1), 53)

        # Global trans-horizon land/sea are constant (2.85, 0.13) without requiring N_s
        for eff in ("trans_horizon_land", "trans_horizon_sea"):
            self.assertEqual(models.itu841.get_parameters("global", eff), (2.85, 0.13))
            self.assertEqual(models.itu841.get_parameters("global", eff, N_s=300.0), (2.85, 0.13))

        # Global rain_rate was replaced by two climatic subregions in P.841-4
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("global", "rain_rate")
        self.assertEqual(models.itu841.get_parameters("tropical_temperate_frequent_rain", "rain_rate"), (2.82, 0.15))
        self.assertEqual(models.itu841.get_parameters("dry_temperate_polar_desert", "rain_rate"), (4.48, 0.11))

        # Kyrgyzstan & China entries introduced in P.841-4
        self.assertEqual(models.itu841.get_parameters("kyrgyzstan_flat", "rain_rate"), (5.95, 0.09))
        self.assertEqual(models.itu841.get_parameters("kyrgyzstan_mountainous", "rain_rate"), (6.70, 0.10))
        self.assertEqual(models.itu841.get_parameters("kyrgyzstan_ysyk_kol", "rain_rate"), (4.73, 0.14))
        self.assertEqual(models.itu841.get_parameters("china_south", "rain_rate"), (3.12, 0.15))
        self.assertEqual(models.itu841.get_parameters("china_north", "rain_rate"), (4.12, 0.13))
        self.assertEqual(models.itu841.get_parameters("china_desert", "rain_rate"), (5.40, 0.10))

        # Verify P.841-4 Equations (5), (6), (7)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=2.85, beta=0.13).value, 0.30, places=2)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=2.82, beta=0.15).value, 0.30, places=2)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0, Q_1=4.48, beta=0.11).value, 0.19, places=2)

    def test_version_3_table_1_russia_brazil_and_australia(self):
        # P.841-3 (2003-04): 46 entries; single global rain_rate; adds Russia (7) & Brazil (4); updates Australia (3)
        models.itu841.change_version(3)
        self.assertEqual(models.itu841.get_version(), 3)
        self.assertEqual(len(models.itu841._ITU841_3._table_1), 46)

        self.assertEqual(models.itu841.get_parameters("global", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_land"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("russia_north_european", "rain_rate"), (4.57, 0.10))
        self.assertEqual(models.itu841.get_parameters("russia_middle_siberian_jakutia", "rain_rate"), (5.04, 0.11))
        self.assertEqual(models.itu841.get_parameters("brazil_equatorial", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("brazil_tropical_maritime", "rain_rate"), (2.25, 0.21))
        self.assertEqual(models.itu841.get_parameters("brazil_tropical_inland", "rain_rate"), (3.00, 0.13))
        self.assertEqual(models.itu841.get_parameters("brazil_subtropical", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("australia_temperate_coastal", "rain_rate"), (2.65, 0.17))
        self.assertEqual(models.itu841.get_parameters("australia_subtropical_coastal", "rain_rate"), (3.15, 0.15))
        self.assertEqual(models.itu841.get_parameters("australia_tropical_arid", "rain_rate"), (4.35, 0.12))

        # Entries added in P.841-4 must not exist in P.841-3
        for reg in ("tropical_temperate_frequent_rain", "dry_temperate_polar_desert", "kyrgyzstan_flat", "china_south"):
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(reg, "rain_rate")

    def test_version_2_table_1_uk_korea_and_early_australia(self):
        # P.841-2 (2001-02): 35 entries; adds UK 40/50 GHz & South Korea; early Australia; no Russia/Brazil rain_rate
        models.itu841.change_version(2)
        self.assertEqual(models.itu841.get_version(), 2)
        self.assertEqual(len(models.itu841._ITU841_2._table_1), 35)

        self.assertEqual(models.itu841.get_parameters("europe_uk_40_50ghz", "rain_slant"), (2.54, 0.13))
        self.assertEqual(models.itu841.get_parameters("south_korea", "rain_rate"), (4.6, 0.12))
        self.assertEqual(models.itu841.get_parameters("australia_temperate_coastal", "rain_rate"), (2.25, 0.21))
        self.assertEqual(models.itu841.get_parameters("australia_subtropical_coastal", "rain_rate"), (3.01, 0.15))
        self.assertEqual(models.itu841.get_parameters("australia_tropical_arid", "rain_rate"), (4.35, 0.11))

        # Russia (rain_rate) and Brazil were added in P.841-3
        for reg in ("russia_north_european", "brazil_equatorial"):
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(reg, "rain_rate")

    def test_version_1_table_1_split_sea_and_rain_rate(self):
        # P.841-1 (1999-10): 33 entries; introduces rain_rate column & splits NW Europe sea trans-horizon
        models.itu841.change_version(1)
        self.assertEqual(models.itu841.get_version(), 1)
        self.assertEqual(len(models.itu841._ITU841_1._table_1), 33)

        self.assertEqual(models.itu841.get_parameters("global", "rain_rate"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("europe_north_west_1.3ghz", "trans_horizon_sea"), (4.9, 0.11))
        self.assertEqual(models.itu841.get_parameters("europe_north_west_11ghz", "trans_horizon_sea"), (3.7, 0.19))
        self.assertEqual(models.itu841.get_parameters("australia_temperate_coastal", "rain_rate"), (2.25, 0.21))
        self.assertEqual(models.itu841.get_parameters("australia_subtropical_coastal", "rain_rate"), (3.01, 0.15))
        self.assertEqual(models.itu841.get_parameters("australia_tropical_arid", "rain_rate"), (4.35, 0.11))

        # Unsplit NW Europe sea entry was replaced in P.841-1; UK 40/50 GHz and South Korea were added in P.841-2
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("europe_north_west", "trans_horizon_sea")
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("europe_uk_40_50ghz", "rain_slant")
        with self.assertRaises(ValueError):
            models.itu841.get_parameters("south_korea", "rain_rate")

    def test_version_0_table_1_and_all_versions_roundtrip(self):
        # P.841-0 (1992-03): 28 entries; no rain_rate column; unsplit NW Europe sea trans-horizon (5.0, 0.11)
        models.itu841.change_version(0)
        self.assertEqual(models.itu841.get_version(), 0)
        self.assertEqual(len(models.itu841._ITU841_0._table_1), 28)

        self.assertEqual(models.itu841.get_parameters("europe_north_west", "trans_horizon_sea"), (5.0, 0.11))
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_land"), (2.85, 0.13))
        self.assertEqual(models.itu841.get_parameters("global", "trans_horizon_sea"), (2.85, 0.13))

        # No rain_rate column or split NW Europe sea entries in P.841-0
        for reg, eff in (
            ("global", "rain_rate"),
            ("australia_temperate_coastal", "rain_rate"),
            ("europe_north_west_1.3ghz", "trans_horizon_sea"),
            ("europe_north_west_11ghz", "trans_horizon_sea"),
        ):
            with self.assertRaises(ValueError):
                models.itu841.get_parameters(reg, eff)

        # Verify P.841-0 continuous Eq. (2) matching Fig. 1 and Eq. (5)
        self.assertAlmostEqual(models.itu841.conversion_factor(30.0).value, 2.85 * (3.0 ** (-0.13)), places=12)
        self.assertAlmostEqual(models.itu841.conversion_factor(100.0).value, 1.0, places=12)
        self.assertAlmostEqual(models.itu841.worst_month_to_annual(1.0).value, 0.30, places=2)

        # Verify metadata, Table 1 counts, and exact roundtrip across all 8 versions (0..7)
        expected_meta = {
            0: (1992, 3, 28),
            1: (1999, 10, 33),
            2: (2001, 2, 35),
            3: (2003, 4, 46),
            4: (2005, 3, 53),
            5: (2016, 9, 51),
            6: (2019, 8, 51),
            7: (2022, 8, 51),
        }
        p_test = np.array([1e-6, 0.01, 1.0, 3.0, 10.0])
        for version, (year, month, n_static) in expected_meta.items():
            models.itu841.change_version(version)
            inst = getattr(models.itu841, "__model").instance
            self.assertEqual((inst.__version__, inst.year, inst.month), (version, year, month))
            self.assertEqual(len(inst._table_1), n_static)
            for (reg, eff), (q1_exp, beta_exp) in inst._table_1.items():
                q1, beta = models.itu841.get_parameters(reg, eff)
                self.assertEqual((q1, beta), (q1_exp, beta_exp))
                pw = models.itu841.annual_to_worst_month(p_test, Q_1=q1, beta=beta)
                p_back = models.itu841.worst_month_to_annual(pw, Q_1=q1, beta=beta)
                # Only assert roundtrip where pw did not saturate at 100%
                unsat = pw.value < 100.0
                np.testing.assert_allclose(p_back.value[unsat], p_test[unsat], atol=1e-10, rtol=1e-10)

        # Input type preservation (scalar, list, Quantity)
        models.itu841.change_version(0)
        self.assertEqual(models.itu841.conversion_factor(1.0 * u.pct).value, 2.85)
        res_list = models.itu841.annual_to_worst_month([0.1, 1.0])
        self.assertEqual(res_list.shape, (2,))
        self.assertEqual(res_list.unit, u.pct)


# Regression tests for confirmed fuzz-testing bugs in itur.models.itu841.


@pytest.mark.parametrize("Q_1,beta", [(2.85, 0.13), (1.0, 0.13), (6.7, 0.10)])
def test_conversion_factor_nan_propagates(Q_1, beta):
    """NaN probability inputs must propagate as NaN rather than finite values."""
    res_scalar = itu841.conversion_factor(np.nan, Q_1=Q_1, beta=beta)
    assert res_scalar.unit == u.dimensionless_unscaled
    assert np.isnan(res_scalar.value)

    res_arr = itu841.conversion_factor(np.array([np.nan, 1.0]), Q_1=Q_1, beta=beta)
    assert np.isnan(res_arr.value[0])
    assert np.isclose(res_arr.value[1], Q_1, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("Q_1,beta", [(2.85, 0.13), (1.0, 0.13), (6.7, 0.10)])
@pytest.mark.parametrize("cumulative", [False, True])
def test_worst_month_to_annual_nan_propagates(Q_1, beta, cumulative):
    """NaN probability inputs must propagate as NaN in worst_month_to_annual."""
    res_scalar = itu841.worst_month_to_annual(np.nan, Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert res_scalar.unit == u.pct
    assert np.isnan(res_scalar.value)

    pw_arr = np.array([np.nan, 1.0])
    res_arr = itu841.worst_month_to_annual(pw_arr, Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert np.isnan(res_arr.value[0])
    expected = itu841.worst_month_to_annual(1.0, Q_1=Q_1, beta=beta, cumulative=cumulative).value
    assert np.isclose(res_arr.value[1], expected, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("Q_1,beta", [(2.85, 0.13), (1.0, 0.13)])
@pytest.mark.parametrize("cumulative", [False, True])
def test_annual_to_worst_month_nan_propagates(Q_1, beta, cumulative):
    """NaN probability inputs must propagate as NaN in annual_to_worst_month."""
    res = itu841.annual_to_worst_month(np.nan, Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert res.unit == u.pct
    assert np.isnan(res.value)

    res_arr = itu841.annual_to_worst_month(np.array([np.nan, 1.0]), Q_1=Q_1, beta=beta, cumulative=cumulative)
    assert np.isnan(res_arr.value[0])
    expected = itu841.annual_to_worst_month(1.0, Q_1=Q_1, beta=beta, cumulative=cumulative).value
    assert np.isclose(res_arr.value[1], expected, rtol=0.0, atol=1e-15)


@pytest.mark.parametrize(
    "func",
    [
        itu841.conversion_factor,
        itu841.annual_to_worst_month,
        itu841.worst_month_to_annual,
    ],
)
def test_none_input_raises_type_error(func):
    """None probability inputs must raise TypeError instead of becoming NaN."""
    with pytest.raises(TypeError, match="None"):
        func(None)


@pytest.mark.parametrize(
    "Q_1,beta",
    [
        (1.0, 0.13),
        (2.0, 0.70),
        (1.0, 0.99),
        (1.5, 0.50),
        (2.5, 0.95),
    ],
)
def test_worst_month_to_annual_clamps_q_ge_1_when_q3_below_1(Q_1, beta):
    """When Q_3 < 1, worst_month_to_annual must enforce Q >= 1 (p <= p_w) and invert accurately."""
    Q_3 = Q_1 * (3.0 ** (-beta))
    assert Q_3 < 1.0

    p_grid = np.array([0.0, 1e-6, 1e-3, 0.05, 0.2, 0.5, 1.0, 1.5, 2.5, 3.0, 10.0, 30.0, 60.0, 100.0])
    pw = itu841.annual_to_worst_month(p_grid, Q_1=Q_1, beta=beta)
    p_back = itu841.worst_month_to_annual(pw, Q_1=Q_1, beta=beta)

    np.testing.assert_allclose(p_back.value, p_grid, rtol=1e-10, atol=1e-10)
    assert np.all(p_back.value <= pw.value + 1e-12)

    # Also verify cumulative mode
    qw = itu841.annual_to_worst_month(100.0 - p_grid, Q_1=Q_1, beta=beta, cumulative=True)
    q_back = itu841.worst_month_to_annual(qw, Q_1=Q_1, beta=beta, cumulative=True)
    np.testing.assert_allclose(q_back.value, 100.0 - p_grid, rtol=1e-10, atol=1e-10)


def test_worst_month_to_annual_random_q3_below_1_roundtrip():
    """Random valid (Q_1, beta) pairs with Q_3 < 1 must round-trip cleanly and satisfy p <= p_w."""
    rng = np.random.default_rng(841)
    p_grid = np.geomspace(1e-6, 100.0, 50)
    checked = 0
    while checked < 40:
        beta = float(rng.uniform(0.01, 0.99))
        Q_1 = float(rng.uniform(1.0, min(12.0, 3.0**beta)))
        if Q_1 * (3.0 ** (-beta)) >= 1.0:
            continue
        pw = itu841.annual_to_worst_month(p_grid, Q_1=Q_1, beta=beta)
        p_back = itu841.worst_month_to_annual(pw, Q_1=Q_1, beta=beta)
        np.testing.assert_allclose(p_back.value, p_grid, rtol=1e-9, atol=1e-9)
        assert np.all(p_back.value <= pw.value + 1e-12)
        checked += 1


@pytest.mark.parametrize("version", [5, 6, 7])
@pytest.mark.parametrize("effect", ["trans_horizon_land", "trans_horizon_sea"])
@pytest.mark.parametrize("N_s", [381.0, 400.0, 1e6])
def test_global_trans_horizon_high_ns_clamped_without_warning(version, effect, N_s):
    """High finite N_s must clamp Q_1 to [1, 12] without overflow warnings."""
    itu841.change_version(version)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        Q_1, beta = itu841.get_parameters("global", effect, N_s=N_s)
    assert not caught
    assert type(Q_1) is float
    assert type(beta) is float
    assert Q_1 == 1.0
    assert beta == 0.13
    # Must be directly usable by conversion_factor
    assert np.isfinite(itu841.conversion_factor(1.0, Q_1=Q_1, beta=beta).value)


@pytest.mark.parametrize("version", [5, 6, 7])
@pytest.mark.parametrize("effect", ["trans_horizon_land", "trans_horizon_sea"])
@pytest.mark.parametrize("N_s", [np.nan, np.inf, -np.inf])
def test_global_trans_horizon_nonfinite_ns_raises(version, effect, N_s):
    """Non-finite N_s values must raise ValueError."""
    itu841.change_version(version)
    with pytest.raises(ValueError, match="finite"):
        itu841.get_parameters("global", effect, N_s=N_s)


def test_global_trans_horizon_boundary_ns_returns_float():
    """Nominal and near-boundary N_s return plain float Q_1 in [1, 12]."""
    itu841.change_version(7)
    ns_crit = 75.0 * np.log(160.0)
    q_lo, b_lo = itu841.get_parameters("global", "trans_horizon_land", N_s=ns_crit - 1e-4)
    assert type(q_lo) is float
    assert 1.0 <= q_lo <= 12.0
    assert b_lo == 0.13

    q_300, _ = itu841.get_parameters("global", "trans_horizon_land", N_s=300.0)
    assert type(q_300) is float
    assert np.isclose(q_300, 5.8 - 0.03 * np.exp(4.0), rtol=0.0, atol=1e-15)


@pytest.mark.parametrize("eps", [1e-8, 1e-10, 1e-12, 1e-14, 1e-15])
def test_worst_month_to_annual_no_cancellation_near_q3_ten_thirds(eps):
    """As Q_3 approaches (10/3)-, worst_month_to_annual must not suffer catastrophic cancellation."""
    beta = 0.13
    Q_3 = 10.0 / 3.0 - eps
    Q_1 = Q_3 * (3.0**beta)

    p_100 = itu841.worst_month_to_annual(100.0, Q_1=Q_1, beta=beta).value
    assert p_100 == 100.0

    pw_30 = 30.0 * Q_3
    pw_mid = 0.5 * (pw_30 + 100.0)
    p_mid = itu841.worst_month_to_annual(pw_mid, Q_1=Q_1, beta=beta).value
    # As Q_3 -> 10/3-, p(pw_mid) -> sqrt(30 * 100) ≈ 54.77225575
    assert np.isclose(p_mid, np.sqrt(3000.0), rtol=0.05)


def test_worst_month_to_annual_and_conversion_factor_no_overflow_warning():
    """Eager branch evaluations must not emit RuntimeWarning for extreme valid parameters."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", RuntimeWarning)
        p_out = itu841.worst_month_to_annual(np.array([0.0, 1.0, 50.0, 100.0]), Q_1=2.85, beta=0.999)
        q_out = itu841.conversion_factor(np.array([0.0, 1e-320, 1.0, 100.0]), Q_1=2.85, beta=0.99)
    assert not caught
    assert np.all(np.isfinite(p_out.value))
    assert np.all(np.isfinite(q_out.value))
