import numpy as np
import pytest
from astropy import units as u

from itur import models
from itur.models import itu1815

try:
    from test.hermetic import HermeticTestCase
except ImportError:
    from hermetic import HermeticTestCase


class TestFunctionsRecommendation1815(HermeticTestCase):
    MODEL_VERSIONS = {"itu1815": 1}

    # Official SG3 ValEx P.1815-1 DIFF-ATT inputs
    _P_GRID = np.array([5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.003, 0.002, 0.001])
    _A1_GRID = np.array(
        [
            1.74713409666971,
            2.52634649999471,
            3.3442580637972,
            5.26764372987366,
            8.92924627793825,
            12.2231298071711,
            15.2263617453059,
            21.2127436404787,
            28.2951690569083,
            34.1693172781348,
            39.1655222024612,
            48.1804262969282,
            57.3882855495233,
            63.9627630222241,
            68.8619439744163,
            76.1821692561692,
        ]
    )
    _A2_GRID = np.array(
        [
            1.79314007006043,
            2.59166056276219,
            3.42944654787248,
            5.39840552587587,
            9.16098855989742,
            12.5392297577638,
            15.6145580843497,
            21.7335329208538,
            28.9575156543922,
            34.9384827185333,
            40.0185970355149,
            49.1690402173951,
            58.4929456432785,
            65.1340287875149,
            70.0717065803952,
            77.4237517111765,
        ]
    )

    def setUp(self):
        super().setUp()
        self.versions = [1]

    @classmethod
    def test_all_functions_1815(cls):
        models.itu1815.rain_correlation(30.24 * u.km)
        models.itu1815.attenuation_correlation(30.24 * u.km)
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=3.75447856475501,
            P_dist=cls._P_GRID,
            A_dist=cls._A1_GRID,
        )
        p2 = models.itu1815.lognormal_rain_parameters(
            P_rain=4.00992699332644,
            P_dist=cls._P_GRID,
            A_dist=cls._A2_GRID,
        )
        models.itu1815.joint_rain_attenuation_probability(3.0 * u.dB, 5.0 * u.dB, d=30.24 * u.km, params1=p1, params2=p2)
        models.itu1815.differential_rain_attenuation_probability(
            3.0 * u.dB,
            7.0 * u.dB,
            d_threshold=5.0 * u.dB,
            d=30.24 * u.km,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=cls._P_GRID,
            A_dist1=cls._A1_GRID,
        )
        models.itu1815.differential_rain_attenuation_probability(
            3.0 * u.dB,
            7.0 * u.dB,
            c=2.0 * u.dB,
            d=30.24 * u.km,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=cls._P_GRID,
            A_dist1=cls._A1_GRID,
        )

    def test_1815(self):
        for version in self.versions:
            models.itu1815.change_version(version)
            self.test_all_functions_1815()
            self.assertEqual(models.itu1815.get_version(), version)

    def test_correlations_equations_units_and_vectorization(self):
        # Annex 2 Eq. (3) and Eq. (5) boundary values and unit conversions
        self.assertAlmostEqual(float(models.itu1815.rain_correlation(0.0)), 1.0, places=15)
        self.assertAlmostEqual(float(models.itu1815.attenuation_correlation(0.0)), 1.0, places=15)

        d_km = 30.24
        self.assertAlmostEqual(float(models.itu1815.rain_correlation(d_km)), 0.722317218102026, places=14)
        self.assertAlmostEqual(float(models.itu1815.attenuation_correlation(d_km)), 0.402832188745961, places=14)
        self.assertAlmostEqual(
            float(models.itu1815.rain_correlation(d_km * 1000.0 * u.m)),
            float(models.itu1815.rain_correlation(d_km * u.km)),
            places=14,
        )
        self.assertAlmostEqual(
            float(models.itu1815.attenuation_correlation(d_km * 1000.0 * u.m)),
            float(models.itu1815.attenuation_correlation(d_km * u.km)),
            places=14,
        )

        # Monotonically decreasing with distance and supports vector inputs
        d_vec = np.array([0.0, 10.0, 30.24, 100.0, 500.0]) * u.km
        rho_r = models.itu1815.rain_correlation(d_vec)
        rho_a = models.itu1815.attenuation_correlation(d_vec)
        self.assertEqual(rho_r.shape, d_vec.shape)
        self.assertEqual(rho_a.shape, d_vec.shape)
        self.assertTrue(np.all(np.diff(rho_r) < 0.0))
        self.assertTrue(np.all(np.diff(rho_a) < 0.0))

        with self.assertRaises(ValueError):
            models.itu1815.rain_correlation(-1.0)
        with self.assertRaises(ValueError):
            models.itu1815.attenuation_correlation(-0.1)

    def test_valex_official_diff_att_exact_match(self):
        # Verify all intermediate and final quantities from SG3 ValEx P.1815-1 DIFF-ATT
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=3.75447856475501,
            P_dist=self._P_GRID,
            A_dist=self._A1_GRID,
        )
        p2 = models.itu1815.lognormal_rain_parameters(
            P_rain=4.00992699332644,
            P_dist=self._P_GRID,
            A_dist=self._A2_GRID,
        )
        self.assertAlmostEqual(p1[0], 1.3602005650247, places=12)
        self.assertAlmostEqual(p1[1], 0.87201954641988, places=12)
        self.assertAlmostEqual(p1[3], 1.77991684003023, places=12)
        self.assertAlmostEqual(p2[0], 1.29469577768887, places=12)
        self.assertAlmostEqual(p2[1], 0.903707088183494, places=12)
        self.assertAlmostEqual(p2[3], 1.74953525721857, places=12)

        pr_ad = models.itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.24, params1=p1, params2=p2)
        pr_bd = models.itu1815.joint_rain_attenuation_probability(7.0, 5.0, d=30.24, params1=p1, params2=p2)
        self.assertAlmostEqual(pr_ad.value, 0.426474160068143, places=12)
        self.assertAlmostEqual(pr_bd.value, 0.215313079999987, places=12)

        pr_diff_d = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            d_threshold=5.0,
            d=30.24,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=self._P_GRID,
            A_dist1=self._A1_GRID,
        )
        pr_diff_c = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            c=2.0,
            d=30.24,
            params1=p1,
            params2=p2,
            lat1=-22.9,
            el1=55.1341018794314,
            P_dist1=self._P_GRID,
            A_dist1=self._A1_GRID,
        )
        self.assertAlmostEqual(pr_diff_d.value, 1.42809269975779, places=7)
        self.assertAlmostEqual(pr_diff_c.value, 1.25030623726039, places=7)

    def test_automatic_p618_worst_month_and_edge_cases(self):
        # Automatic P.618 / P.837 / WGS-84 distance mode (d=None)
        pr_annual = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            c=2.0,
            lat1=-22.9,
            lon1=-47.2,
            el1=55.13,
            hs1=0.685,
            lat2=-22.69,
            lon2=-47.01,
            el2=55.17,
            hs2=0.584,
            f=29.8,
        )
        # Annex 1 Section 3 worst-month mode via ITU-R P.841 exceeds annual probability
        pr_wm = models.itu1815.differential_rain_attenuation_probability(
            a=3.0,
            b=7.0,
            c=2.0,
            lat1=-22.9,
            lon1=-47.2,
            el1=55.13,
            hs1=0.685,
            lat2=-22.69,
            lon2=-47.01,
            el2=55.17,
            hs2=0.584,
            f=29.8,
            worst_month=True,
        )
        self.assertGreater(pr_annual.value, 0.0)
        self.assertGreater(pr_wm.value, pr_annual.value)

        # Identical sites (d=0): rho_r=1, rho_a=1 => Pr(A1>=a1, A2>=a2) == Pr(A1>=max(a1,a2))
        p1 = models.itu1815.lognormal_rain_parameters(
            P_rain=3.75447856475501,
            P_dist=self._P_GRID,
            A_dist=self._A1_GRID,
        )
        j_coloc = models.itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=0.0, params1=p1, params2=p1)
        j_same = models.itu1815.joint_rain_attenuation_probability(5.0, 5.0, d=0.0, params1=p1, params2=p1)
        self.assertAlmostEqual(j_coloc.value, j_same.value, places=12)

        # Zero-width interval a == b gives 0%
        self.assertEqual(
            models.itu1815.differential_rain_attenuation_probability(5.0, 5.0, c=2.0, d=30.0, params1=p1, params2=p1).value,
            0.0,
        )

        # Dry site (P_rain = 0%) gives 0% joint and differential probability
        p_dry = models.itu1815.lognormal_rain_parameters(P_rain=0.0)
        self.assertEqual(p_dry[2].value, 0.0)
        self.assertEqual(
            models.itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p_dry, params2=p1).value,
            0.0,
        )

        # c >= a (so A1 - c <= 0 for part of the interval) evaluates cleanly
        pr_large_c = models.itu1815.differential_rain_attenuation_probability(
            a=2.0, b=6.0, c=4.0, d=30.24, params1=p1, params2=p1, Pr_a=2.8, Pr_b=0.9
        )
        self.assertTrue(0.0 <= pr_large_c.value <= 2.8)

        # Validation errors
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(7.0, 3.0, c=2.0, d=30.0, params1=p1, params2=p1)
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(3.0, 7.0, d=30.0, params1=p1, params2=p1)
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(
                3.0, 7.0, c=2.0, d_threshold=5.0, d=30.0, params1=p1, params2=p1
            )
        with self.assertRaises(ValueError):
            models.itu1815.differential_rain_attenuation_probability(
                3.0, 7.0, c=2.0, d=30.0, params1=p1, params2=p1, delta=0.0
            )


# Regression tests for ITU-R P.1815 (itu1815) fuzz findings
_P_GRID = np.array([5.0, 1.0, 0.1, 0.01])
_A_GRID = np.array([1.7, 5.2, 21.2, 48.2])


def _ref_params():
    return itu1815.lognormal_rain_parameters(P_rain=5.0, P_dist=_P_GRID, A_dist=_A_GRID)


def test_joint_prob_near_zero_distance_no_linalg_error() -> None:
    p = _ref_params()
    out = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=1e-10, params1=p, params2=p)
    ref = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=0.0, params1=p, params2=p)
    assert np.isfinite(out.value)
    np.testing.assert_allclose(out.value, ref.value, rtol=1e-4)


def test_nan_thresholds_propagate() -> None:
    p = _ref_params()
    assert np.isnan(itu1815.joint_rain_attenuation_probability(np.nan, 5.0, d=30.0, params1=p, params2=p).value)
    assert np.isnan(itu1815.joint_rain_attenuation_probability(np.nan, np.nan, d=30.0, params1=p, params2=p).value)
    assert np.isnan(itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=np.nan, d=30.0, params1=p, params2=p).value)
    assert np.isnan(
        itu1815.differential_rain_attenuation_probability(3.0, 7.0, d_threshold=np.nan, d=30.0, params1=p, params2=p).value
    )
    assert np.isnan(itu1815.differential_rain_attenuation_probability(np.nan, 7.0, c=2.0, d=30.0, params1=p, params2=p).value)


def test_params_quantity_unit_conversion() -> None:
    p = _ref_params()
    p3_pct = (p[0], p[1], 5.0 * u.percent)
    p3_one = (p[0], p[1], (5.0 * u.percent).to(u.dimensionless_unscaled))
    j_pct = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p3_pct, params2=p3_pct)
    j_one = itu1815.joint_rain_attenuation_probability(3.0, 5.0, d=30.0, params1=p3_one, params2=p3_one)
    np.testing.assert_allclose(j_one.value, j_pct.value, rtol=1e-12)

    d_pct = itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d=30.0, params1=p3_pct, params2=p3_pct)
    d_one = itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=2.0, d=30.0, params1=p3_one, params2=p3_one)
    np.testing.assert_allclose(d_one.value, d_pct.value, rtol=1e-12)

    with pytest.raises(u.UnitConversionError):
        itu1815.joint_rain_attenuation_probability(
            3.0, 5.0, d=30.0, params1=(p[0], p[1], 5.0 * u.km), params2=(p[0], p[1], 5.0 * u.km)
        )


def test_negative_p_rain_rejected() -> None:
    with pytest.raises(ValueError, match="P_rain"):
        itu1815.lognormal_rain_parameters(P_rain=-5.0, P_dist=_P_GRID, A_dist=_A_GRID)


def test_negative_thresholds_handing() -> None:
    p = _ref_params()
    joint_neg = itu1815.joint_rain_attenuation_probability(3.0, -1.0, d=30.0, params1=p, params2=p)
    marginal = itu1815.joint_rain_attenuation_probability(3.0, -10.0, d=30.0, params1=p, params2=p)
    np.testing.assert_allclose(joint_neg.value, marginal.value, rtol=1e-12)
    assert joint_neg.value > itu1815.joint_rain_attenuation_probability(3.0, 0.0, d=30.0, params1=p, params2=p).value

    diff_neg_dt = itu1815.differential_rain_attenuation_probability(3.0, 7.0, d_threshold=-1.0, d=30.0, params1=p, params2=p)
    assert diff_neg_dt.value == 0.0

    diff_huge_c = itu1815.differential_rain_attenuation_probability(3.0, 7.0, c=1e9, d=30.0, params1=p, params2=p)
    assert diff_huge_c.value == 0.0
