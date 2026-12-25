from __future__ import annotations

import warnings
from typing import Any

import numpy as np
from astropy import units as u

from itur._typing import NumberLike
from itur.models.itu1144 import bilinear_2D_interpolator
from itur.utils import (
    dataset_dir,
    get_input_type,
    load_data,
    load_data_interpolator,
    prepare_input_array,
    prepare_output_array,
    prepare_quantity,
)


def _load_840_interpolator(path_lat, path_lon, path_values):
    """Load an ITU-R P.840 Lred grid and repair corrupted NaN cells in row 1."""
    lats = load_data(dataset_dir / path_lat)
    lons = load_data(dataset_dir / path_lon)
    vals = np.array(load_data(dataset_dir / path_values), dtype=float, copy=True)
    nan_rows = np.where(np.isnan(vals).any(axis=1))[0]
    for row in nan_rows:
        if 0 < row < vals.shape[0] - 1:
            nan_cols = np.isnan(vals[row])
            vals[row, nan_cols] = 0.5 * (vals[row - 1, nan_cols] + vals[row + 1, nan_cols])
    return bilinear_2D_interpolator(lats, lons, vals)


def __fcn_columnar_content_reduced_liquid__(Lred, lat, lon, p, available_p=None):
    if available_p is None:
        available_p = np.array(
            [0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0, 50.0, 60.0, 70.0, 80.0, 90.0, 95.0, 99.0]
        )

    if not np.isfinite(p) or p <= 0:
        return np.full(np.shape(lat), np.nan, dtype=float)

    if p < available_p[0] or p > available_p[-1]:
        warnings.warn(
            f"Probability p={p}% is outside the supported range "
            f"[{available_p[0]}%, {available_p[-1]}%] for ITU-R P.840; "
            "extrapolating.",
            RuntimeWarning,
            stacklevel=2,
        )

    if p in available_p:
        p_below = p_above = p
        pExact = True
    else:
        pExact = False
        idx = available_p.searchsorted(p, side="right") - 1
        idx = np.clip(idx, 0, len(available_p) - 2)

        p_below = available_p[idx]
        p_above = available_p[idx + 1]

    # Compute the values of Lred_a
    Lred_a = Lred(lat, lon, p_above)
    if not pExact:
        Lred_b = Lred(lat, lon, p_below)
        Lred = Lred_b + (Lred_a - Lred_b) * (np.log(p) - np.log(p_below)) / (np.log(p_above) - np.log(p_below))
        return np.where(np.isnan(Lred), np.nan, np.maximum(Lred, 0.0))
    return Lred_a


class __ITU840__:
    """Attenuation due to clouds and fog: This Recommendation provides methods
    to predict the attenuation due to clouds and fog on Earth-space paths.

    Available versions include:

       * P.840-1 (1994-08) (Superseded)
       * P.840-2 (1997-08) (Superseded)
       * P.840-3 (1999-10) (Superseded)
       * P.840-4 (2009-10) (Superseded)
       * P.840-5 (2012-02) (Superseded)
       * P.840-6 (2013-09) (Superseded)
       * P.840-7 (2017-12) (Superseded)
       * P.840-8 (2019-08) (Superseded)
       * P.840-9 (2023-08) (Current version)
    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.840 recommendation.

    def __init__(self, version=9):
        if version == 9:
            self.instance = _ITU840_9_()
        elif version == 8:
            self.instance = _ITU840_8_()
        elif version == 7:
            self.instance = _ITU840_7_()
        elif version == 6:
            self.instance = _ITU840_6_()
        elif version == 5:
            self.instance = _ITU840_5_()
        elif version == 4:
            self.instance = _ITU840_4_()
        elif version == 3:
            self.instance = _ITU840_3_()
        elif version == 2:
            self.instance = _ITU840_2_()
        elif version == 1:
            self.instance = _ITU840_1_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.840 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def specific_attenuation_coefficients(self, f, T):
        # Abstract method to compute the specific attenuation coefficients
        fcn = np.vectorize(self.instance.specific_attenuation_coefficients, otypes=[float])
        return fcn(f, T)

    def columnar_content_reduced_liquid(self, lat, lon, p):
        # Abstract method to compute the columnar content of reduced liquid
        if hasattr(self.instance, "columnar_content_reduced_liquid"):
            return self.instance.columnar_content_reduced_liquid(lat, lon, p)
        available_p = getattr(self.instance, "available_p", None)
        fcn = np.vectorize(__fcn_columnar_content_reduced_liquid__, excluded=[0, 1, 2, 4], otypes=[np.ndarray])
        return np.array(fcn(self.instance.Lred, lat, lon, p, available_p).tolist())

    def cloud_attenuation(self, lat, lon, el, f, p, Lred=None):
        # Abstract method to compute the cloud attenuation
        el_arr = np.asarray(el, dtype=float)
        bad_el = (el_arr <= 0) | (el_arr > 90)
        if np.any(bad_el):
            warnings.warn(
                "Elevation angle el must be strictly positive (5 to 90 deg) for ITU-R P.840 cloud attenuation.",
                RuntimeWarning,
                stacklevel=2,
            )
        if hasattr(self.instance, "cloud_liquid_mass_absorption_coefficient"):
            KL = np.vectorize(self.instance.cloud_liquid_mass_absorption_coefficient, otypes=[float])(f)
        else:
            KL = self.specific_attenuation_coefficients(f, T=0)
        if Lred is None:
            Lred = self.columnar_content_reduced_liquid(lat, lon, p)
        with np.errstate(divide="ignore", invalid="ignore"):
            A = Lred * KL / np.sin(np.deg2rad(el_arr))
        return np.where(bad_el, np.nan, A)

    def cloud_attenuation_lognormal(self, lat, lon, el, f, p):
        # Compute cloud attenuation using the log-normal approximation (Eq. 15)
        if hasattr(self.instance, "cloud_attenuation_lognormal"):
            return self.instance.cloud_attenuation_lognormal(lat, lon, el, f, p)
        from scipy.stats import norm

        el_arr = np.asarray(el, dtype=float)
        if np.any((el_arr <= 0) | (el_arr > 90)):
            warnings.warn(
                "Elevation angle el must be strictly positive (5 to 90 deg) for ITU-R P.840 cloud attenuation.",
                RuntimeWarning,
                stacklevel=2,
            )
        if hasattr(self.instance, "cloud_liquid_mass_absorption_coefficient"):
            KL = np.vectorize(self.instance.cloud_liquid_mass_absorption_coefficient, otypes=[float])(f)
        else:
            KL = self.specific_attenuation_coefficients(f, T=0)
        mL, sL, PL = self.lognormal_approximation_coefficient(lat, lon)
        f_arr = np.asarray(f, dtype=float)
        p_arr = np.asarray(p, dtype=float)
        lat_arr = np.asarray(lat, dtype=float)
        lon_arr = np.asarray(lon, dtype=float)
        # Match columnar_content_reduced_liquid's outer broadcasting (p.shape + lat.shape)
        # when both p and spatial coordinates are multi-element arrays.
        if p_arr.ndim > 0 and lat_arr.ndim > 0 and p_arr.shape != lat_arr.shape or p_arr.ndim == 1 and lat_arr.ndim >= 2:
            p_arr = p_arr.reshape(p_arr.shape + (1,) * lat_arr.ndim)
        bad_input = (
            ~np.isfinite(p_arr)
            | (p_arr <= 0)
            | (p_arr > 100.0)
            | ~np.isfinite(lat_arr)
            | (np.abs(lat_arr) > 90)
            | ~np.isfinite(lon_arr)
            | ~np.isfinite(el_arr)
            | (el_arr <= 0)
            | (el_arr > 90)
            | ~np.isfinite(f_arr)
        )
        # Q^{-1}(p/PL): inverse complementary standard normal CDF
        with np.errstate(invalid="ignore", divide="ignore"):
            ratio = np.where(PL > 0, p_arr / PL, 1.0)
            ratio = np.clip(ratio, 1e-12, 1 - 1e-12)
            Q_inv = norm.ppf(1.0 - ratio)
            A = KL * np.exp(mL + sL * Q_inv) / np.sin(np.deg2rad(el_arr))
        # ITU-R P.840-9 §3.3 NOTE: if PL <= 0.02 at any surrounding grid point,
        # cloud liquid water content and attenuation are 0.
        invalid_corner = False
        if hasattr(self.instance, "pclw_valid"):
            invalid_corner = ~self.instance.pclw_valid(lat_arr, lon_arr)
        # Zero where p >= PL, p == 100, PL <= 0.02, any corner has PL <= 0.02, or dry-cell NaN (PL <= 0.02).
        # Preserve NaN for missing mL/sL cells where PL > 0.02 (legacy v4-v8) or NaN from KL/f.
        dry_nan = np.isnan(mL) & (PL <= 0.02)
        A = np.where(
            (p_arr >= PL) | (p_arr == 100.0) | (PL <= 0.02) | invalid_corner | dry_nan,
            0.0,
            A,
        )
        A = np.where(bad_input, np.nan, A)
        return A

    def lognormal_approximation_coefficient(self, lat, lon):
        # Abstract method to compute the lognormal approximation coefficients
        return self.instance.lognormal_approximation_coefficient(lat, lon)


class _ITU840_9_:
    def __init__(self):
        self.__version__ = 9
        self.year = 2023
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.840-9-202308-I/en"

        self._Lred = {}
        self._M = None
        self._sigma = None
        self._Pclw = None
        self._Pclw_valid = None

        # Available exceedance probabilities (%) for annual L(p) maps
        self.available_p = np.array(
            [
                0.01,
                0.02,
                0.03,
                0.05,
                0.1,
                0.2,
                0.3,
                0.5,
                1.0,
                2.0,
                3.0,
                5.0,
                10.0,
                20.0,
                30.0,
                50.0,
                60.0,
                70.0,
                80.0,
                90.0,
                95.0,
                99.0,
                100.0,
            ]
        )

        # Map p value to NPZ filename stem (e.g. 0.01 -> '001')
        self._p_to_stem = {
            0.01: "001",
            0.02: "002",
            0.03: "003",
            0.05: "005",
            0.1: "01",
            0.2: "02",
            0.3: "03",
            0.5: "05",
            1.0: "1",
            2.0: "2",
            3.0: "3",
            5.0: "5",
            10.0: "10",
            20.0: "20",
            30.0: "30",
            50.0: "50",
            60.0: "60",
            70.0: "70",
            80.0: "80",
            90.0: "90",
            95.0: "95",
            99.0: "99",
            100.0: "100",
        }

    def Lred(self, lat, lon, p):
        if not self._Lred:
            for p_load, stem in self._p_to_stem.items():
                self._Lred[float(p_load)] = load_data_interpolator(
                    "840/v9_lat.npz", "840/v9_lon.npz", f"840/v9_l_{stem}.npz", bilinear_2D_interpolator, flip_ud=False
                )

        return self._Lred[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def M(self, lat, lon):
        if self._M is None:
            self._M = load_data_interpolator(
                "840/v9_lat.npz", "840/v9_lon.npz", "840/v9_ml.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._M(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def sigma(self, lat, lon):
        if self._sigma is None:
            self._sigma = load_data_interpolator(
                "840/v9_lat.npz", "840/v9_lon.npz", "840/v9_sl.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._sigma(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Pclw(self, lat, lon):
        if self._Pclw is None:
            self._Pclw = load_data_interpolator(
                "840/v9_lat.npz", "840/v9_lon.npz", "840/v9_pl.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._Pclw(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def pclw_valid(self, lat, lon):
        """Exact 4-corner PL > 0.02 check on the 0.25 deg P.840-9 grid."""
        if self._Pclw_valid is None:
            pl = load_data(dataset_dir / "840/v9_pl.npz")
            self._Pclw_valid = pl > 0.02

        lat_a = np.asarray(lat, dtype=float)
        lon_a = np.asarray(lon, dtype=float)
        in_bounds = np.isfinite(lat_a) & np.isfinite(lon_a) & (lat_a >= -90.0) & (lat_a <= 90.0)
        r = np.where(in_bounds, (90.0 - lat_a) / 0.25, 0.0)
        c = np.where(in_bounds, np.mod(lon_a, 360.0) / 0.25, 0.0)
        r0 = np.clip(np.floor(r).astype(int), 0, 720)
        r1 = np.clip(np.ceil(r).astype(int), 0, 720)
        c0 = np.clip(np.floor(c).astype(int), 0, 1440)
        c1 = np.clip(np.ceil(c).astype(int), 0, 1440)
        grid = self._Pclw_valid
        all_valid = grid[r0, c0] & grid[r0, c1] & grid[r1, c0] & grid[r1, c1]
        return np.where(in_bounds, all_valid, False)

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        return _ITU840_6_.specific_attenuation_coefficients(f, T)

    @staticmethod
    def cloud_liquid_mass_absorption_coefficient(f):
        """Cloud liquid mass absorption coefficient KL(f) per Eq. 12.

        Defined as KL(f) = Kl(f, T=273.75 K) × (A1·exp(...) + A2·exp(...) + A3)

        Parameters
        ----------
        f : number
            Frequency (GHz)

        Returns
        -------
        KL : float
            Cloud liquid mass absorption coefficient (dB/(kg/m²))
        """
        if np.any(f <= 0):
            raise ValueError("Frequency must be strictly positive (GHz)")
        if np.any(f > 200):
            warnings.warn(
                "ITU-R P.840-9 Eq. (12) cloud liquid mass absorption "
                "coefficient KL(f) is valid for frequencies up to 200 GHz.",
                RuntimeWarning,
                stacklevel=2,
            )
        T_ref = 273.75 - 273.15  # 0.60 °C → T=273.75 K
        Kl = _ITU840_6_.specific_attenuation_coefficients(f, T_ref)
        A1, A2, A3 = 0.1522, 11.51, -10.4912
        f1, f2 = -23.9589, 219.2096
        sigma1, sigma2 = 3.2991e3, 2.7595e6
        correction = A1 * np.exp(-((f - f1) ** 2) / sigma1) + A2 * np.exp(-((f - f2) ** 2) / sigma2) + A3
        return Kl * correction

    def lognormal_approximation_coefficient(self, lat, lon):
        m = self.M(lat, lon)
        sigma = self.sigma(lat, lon)
        Pclw = self.Pclw(lat, lon)

        return m, sigma, Pclw


class _ITU840_8_:
    def __init__(self):
        self.__version__ = 8
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.840-8-201908-S/en"

        self._Lred = {}
        self._M = None
        self._sigma = None
        self._Pclw = None

    # Note: The dataset used in Recommendation ITU-R P.840-8 is the same as the
    # dataset used in Recommendation ITU-R P.840-7 (the zip files included in
    # both recommendations are identical).

    def Lred(self, lat, lon, p):
        if not self._Lred:
            ps = [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99]
            for p_load in ps:
                p_str = str(p_load).replace(".", "")
                self._Lred[float(p_load)] = _load_840_interpolator(
                    "840/v7_lat.npz", "840/v7_lon.npz", f"840/v7_lred_{p_str}.npz"
                )

        return self._Lred[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def M(self, lat, lon):
        if not self._M:
            self._M = load_data_interpolator(
                "840/v7_lat.npz", "840/v7_lon.npz", "840/v7_m.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._M(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def sigma(self, lat, lon):
        if not self._sigma:
            self._sigma = load_data_interpolator(
                "840/v7_lat.npz", "840/v7_lon.npz", "840/v7_sigma.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._sigma(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Pclw(self, lat, lon):
        if not self._Pclw:
            self._Pclw = load_data_interpolator(
                "840/v7_lat.npz", "840/v7_lon.npz", "840/v7_pclw.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._Pclw(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        """ """
        return _ITU840_6_.specific_attenuation_coefficients(f, T)

    def lognormal_approximation_coefficient(self, lat, lon):
        m = self.M(lat, lon)
        sigma = self.sigma(lat, lon)
        Pclw = self.Pclw(lat, lon)

        return m, sigma, Pclw


class _ITU840_7_:
    def __init__(self):
        self.__version__ = 7
        self.year = 2017
        self.month = 12
        self.link = "https://www.itu.int/rec/R-REC-P.840-7-201712-S/en"

        self._Lred = {}
        self._M = {}
        self._sigma = {}
        self._Pclw = {}

    def Lred(self, lat, lon, p):
        if not self._Lred:
            ps = [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99]
            for p_load in ps:
                p_str = str(p_load).replace(".", "")
                self._Lred[float(p_load)] = _load_840_interpolator(
                    "840/v7_lat.npz", "840/v7_lon.npz", f"840/v7_lred_{p_str}.npz"
                )

        return self._Lred[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def M(self, lat, lon):
        if not self._M:
            self._M = load_data_interpolator(
                "840/v7_lat.npz", "840/v7_lon.npz", "840/v7_m.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._M(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def sigma(self, lat, lon):
        if not self._sigma:
            self._sigma = load_data_interpolator(
                "840/v7_lat.npz", "840/v7_lon.npz", "840/v7_sigma.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._sigma(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Pclw(self, lat, lon):
        if not self._Pclw:
            self._Pclw = load_data_interpolator(
                "840/v7_lat.npz", "840/v7_lon.npz", "840/v7_pclw.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._Pclw(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        """ """
        return _ITU840_6_.specific_attenuation_coefficients(f, T)

    def lognormal_approximation_coefficient(self, lat, lon):
        # TODO: This is the wrong method, Need to update
        m = self.M(lat, lon)
        sigma = self.sigma(lat, lon)
        Pclw = self.Pclw(lat, lon)

        return m, sigma, Pclw


class _ITU840_6_:
    def __init__(self):
        self.__version__ = 6
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.840-6-201309-S/en"

        self._Lred = {}
        self._M = {}
        self._sigma = {}
        self._Pclw = {}

    def Lred(self, lat, lon, p):
        if not self._Lred:
            ps = [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99]
            for p_load in ps:
                p_str = str(p_load).replace(".", "")
                self._Lred[float(p_load)] = _load_840_interpolator(
                    "840/v6_lat.npz", "840/v6_lon.npz", f"840/v6_lred_{p_str}.npz"
                )

        return self._Lred[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def M(self, lat, lon):
        if not self._M:
            self._M = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v6_m.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._M(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def sigma(self, lat, lon):
        if not self._sigma:
            self._sigma = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v6_sigma.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._sigma(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Pclw(self, lat, lon):
        if not self._Pclw:
            self._Pclw = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v6_pclw.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._Pclw(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        """ """
        if np.any(f <= 0):
            raise ValueError("Frequency must be strictly positive (GHz)")
        if np.any(f > 1000):
            raise ValueError("Frequency must be introduced in GHz and the maximum range is 1000 GHz")

        T_kelvin = T + 273.15
        if T_kelvin <= 0:
            raise ValueError("Temperature must be strictly above absolute zero (-273.15 deg C).")
        theta = 300.0 / T_kelvin  # Eq. 9

        # Compute the values of the epsilons
        epsilon0 = 77.66 + 103.3 * (theta - 1)  # Eq. 6
        epsilon1 = 0.0671 * epsilon0  # Eq. 7
        epsilon2 = 3.52  # Eq. 8

        # Compute the principal and secondary relaxation frequencies
        fp = 20.20 - 146 * (theta - 1) + 316.0 * (theta - 1) ** 2  # Eq. 10
        fs = 39.8 * fp  # Eq. 11

        # Compute the dielectric permittivity of water
        epsilonp = (
            (epsilon0 - epsilon1) / (1 + (f / fp) ** 2) + (epsilon1 - epsilon2) / (1 + (f / fs) ** 2) + epsilon2
        )  # Eq. 5

        epsilonpp = f * (epsilon0 - epsilon1) / (fp * (1 + (f / fp) ** 2)) + f * (epsilon1 - epsilon2) / (
            fs * (1 + (f / fs) ** 2)
        )  # Eq. 4

        eta = (2 + epsilonp) / epsilonpp  # Eq. 3
        Kl = (0.819 * f) / (epsilonpp * (1 + eta**2))  # Eq. 2

        return Kl  # Specific attenuation coefficient  (dB/km)/(g/m3)

    def lognormal_approximation_coefficient(self, lat, lon):
        m = self.M(lat, lon)
        sigma = self.sigma(lat, lon)
        Pclw = self.Pclw(lat, lon)

        return m, sigma, Pclw


class _ITU840_5_:
    def __init__(self):
        self.__version__ = 5
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.840-5-201202-S/en"

        self._Lred = {}
        self._M = {}
        self._sigma = {}
        self._Pclw = {}

    def Lred(self, lat, lon, p):
        if not self._Lred:
            ps = [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99]
            for p_load in ps:
                p_str = str(p_load).replace(".", "")
                self._Lred[float(p_load)] = _load_840_interpolator(
                    "840/v4_lat.npz", "840/v4_lon.npz", f"840/v4_esawred_{p_str}.npz"
                )

        return self._Lred[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def M(self, lat, lon):
        if not self._M:
            self._M = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v4_wred_lognormal_mean.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._M(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def sigma(self, lat, lon):
        if not self._sigma:
            self._sigma = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v4_wred_lognormal_stdev.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._sigma(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Pclw(self, lat, lon):
        if not self._Pclw:
            self._Pclw = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v4_wred_lognormal_pclw.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._Pclw(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        """ """
        return _ITU840_4_.specific_attenuation_coefficients(f, T)

    def lognormal_approximation_coefficient(self, lat, lon):
        m = self.M(lat, lon)
        sigma = self.sigma(lat, lon)
        Pclw = self.Pclw(lat, lon)

        return m, sigma, Pclw


class _ITU840_4_:
    def __init__(self):
        self.__version__ = 4
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.840-4-200910-S/en"

        self._Lred = {}
        self._M = {}
        self._sigma = {}
        self._Pclw = {}

    def Lred(self, lat, lon, p):
        if not self._Lred:
            ps = [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 30, 50, 60, 70, 80, 90, 95, 99]
            for p_load in ps:
                p_str = str(p_load).replace(".", "")
                self._Lred[float(p_load)] = _load_840_interpolator(
                    "840/v4_lat.npz", "840/v4_lon.npz", f"840/v4_esawred_{p_str}.npz"
                )

        return self._Lred[float(p)](np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def M(self, lat, lon):
        if not self._M:
            self._M = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v4_wred_lognormal_mean.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._M(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def sigma(self, lat, lon):
        if not self._sigma:
            self._sigma = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v4_wred_lognormal_stdev.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._sigma(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    def Pclw(self, lat, lon):
        if not self._Pclw:
            self._Pclw = load_data_interpolator(
                "840/v6_lat.npz", "840/v6_lon.npz", "840/v4_wred_lognormal_pclw.npz", bilinear_2D_interpolator, flip_ud=False
            )

        return self._Pclw(np.array([lat.ravel(), lon.ravel()]).T).reshape(lat.shape)

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        """ """
        if np.any(f <= 0):
            raise ValueError("Frequency must be strictly positive (GHz)")
        if np.any(f > 1000):
            raise ValueError("Frequency must be introduced in GHz and the maximum range is 1000 GHz")

        T_kelvin = T + 273.15
        if T_kelvin <= 0:
            raise ValueError("Temperature must be strictly above absolute zero (-273.15 deg C).")
        theta = 300.0 / T_kelvin  # Eq. 9

        # Compute the values of the epsilons
        epsilon0 = 77.6 + 103.3 * (theta - 1)  # Eq. 6
        epsilon1 = 5.48  # Eq. 7
        epsilon2 = 3.51  # Eq. 8

        # Compute the principal and secondary relaxation frequencies
        fp = 20.09 - 142 * (theta - 1) + 294.0 * (theta - 1) ** 2  # Eq. 10
        fs = 590 - 1500 * (theta - 1)  # Eq. 11
        if abs(fs) <= 1e-12 or abs(fp) <= 1e-12:
            return np.nan

        # Compute the dielectric permittivity of water
        epsilonp = (
            (epsilon0 - epsilon1) / (1 + (f / fp) ** 2) + (epsilon1 - epsilon2) / (1 + (f / fs) ** 2) + epsilon2
        )  # Eq. 5

        epsilonpp = f * (epsilon0 - epsilon1) / (fp * (1 + (f / fp) ** 2)) + f * (epsilon1 - epsilon2) / (
            fs * (1 + (f / fs) ** 2)
        )  # Eq. 4

        eta = (2 + epsilonp) / epsilonpp  # Eq. 3
        Kl = (0.819 * f) / (epsilonpp * (1 + eta**2))  # Eq. 2

        return Kl  # Specific attenuation coefficient  (dB/km)/(g/m3)

    def lognormal_approximation_coefficient(self, lat, lon):
        m = self.M(lat, lon)
        sigma = self.sigma(lat, lon)
        Pclw = self.Pclw(lat, lon)

        return m, sigma, Pclw


class _ITU840_3_:
    def __init__(self):
        self.__version__ = 3
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.840-3-199910-S/en"

    @staticmethod
    def specific_attenuation_coefficients(f, T):
        """ """
        return _ITU840_4_.specific_attenuation_coefficients(f, T)

    def columnar_content_reduced_liquid(self, lat, lon, p):
        raise NotImplementedError(
            f"The 1.5 deg x 1.5 deg digital map files (WREDPxx.TXT) for ITU-R P.840-{self.__version__} "
            "are no longer publicly distributed by the ITU Radiocommunication Bureau. "
            "Provide local measured Lred directly via cloud_attenuation(..., Lred=...)."
        )

    def lognormal_approximation_coefficient(self, lat, lon):
        raise NotImplementedError(
            "The log-normal approximation of cloud liquid water content is only available in ITU-R P.840-4 and later."
        )

    def cloud_attenuation_lognormal(self, lat, lon, el, f, p):
        raise NotImplementedError(
            "The log-normal approximation of cloud liquid water content is only available in ITU-R P.840-4 and later."
        )


class _ITU840_2_(_ITU840_3_):
    def __init__(self):
        self.__version__ = 2
        self.year = 1997
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.840-2-199708-S/en"


class _ITU840_1_(_ITU840_2_):
    def __init__(self):
        self.__version__ = 1
        self.year = 1994
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.840-1-199408-S/en"

    def columnar_content_reduced_liquid(self, lat, lon, p):
        # ITU-R PN.840-1 §3: in the absence of local liquid water column
        # statistics, estimate attenuation using Wt = 0.5 kg/m^2 (0.5 g/m^3
        # over a 1 km cloud thickness).
        lat_arr = np.asarray(lat, dtype=float)
        lon_arr = np.asarray(lon, dtype=float)
        p_arr = np.asarray(p, dtype=float)
        out_shape = p_arr.shape + lat_arr.shape
        out = np.full(out_shape, 0.5, dtype=float)
        bad_coord = ~np.isfinite(lat_arr) | (np.abs(lat_arr) > 90.0) | ~np.isfinite(lon_arr)
        bad_p = ~np.isfinite(p_arr) | (p_arr <= 0.0)
        if p_arr.ndim > 0:
            bad_p = bad_p.reshape(p_arr.shape + (1,) * lat_arr.ndim)
        return np.where(bad_coord | bad_p, np.nan, out)


__model = __ITU840__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.840 recommendation currently being used.

    Parameters
    ----------
    new_version : int
        Number of the version to use.
        Valid values are:

          * 9: Activates Recommendation ITU-R P.840-9 (2023-08) (Current version)
          * 8: Activates Recommendation ITU-R P.840-8 (2019-08) (Superseded)
          * 7: Activates Recommendation ITU-R P.840-7 (2017-12) (Superseded)
          * 6: Activates Recommendation ITU-R P.840-6 (2013-09) (Superseded)
          * 5: Activates Recommendation ITU-R P.840-5 (2012-02) (Superseded)
          * 4: Activates Recommendation ITU-R P.840-4 (2009-10) (Superseded)
          * 3: Activates Recommendation ITU-R P.840-3 (1999-10) (Superseded)
          * 2: Activates Recommendation ITU-R P.840-2 (1997-08) (Superseded)
          * 1: Activates Recommendation ITU-R P.840-1 (1994-08) (Superseded)
    """
    global __model
    __model = __ITU840__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.840 recommendation currently being used.

    Returns
    -------
    version : int
        Version currently being used.
    """
    return __model.__version__


def specific_attenuation_coefficients(f: NumberLike, T: NumberLike) -> Any:
    r"""
    Compute the specific attenuation coefficient for cloud attenuation.

    A method to compute the specific attenuation coefficient. The method is
    based on Rayleigh scattering, which uses a double-Debye model for the
    dielectric permittivity of water.

    This model can be used to calculate the value of the specific attenuation
    coefficient for frequencies up to 1000 GHz. Recommendations ITU-R P.840-1
    through P.840-5 use :math:`\varepsilon_0 = 77.6 + 103.3(\theta - 1)`,
    :math:`\varepsilon_1 = 5.48`, and :math:`\varepsilon_2 = 3.51`; starting
    with ITU-R P.840-6, these were updated to
    :math:`\varepsilon_0 = 77.66 + 103.3(\theta - 1)`,
    :math:`\varepsilon_1 = 0.0671 \varepsilon_0`, and
    :math:`\varepsilon_2 = 3.52`.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    T : number or Quantity
        Temperature (degrees C).

    Returns
    -------
    Kl : float or numpy.ndarray
        Specific attenuation coefficient ((dB/km)/(g/m^3)).

    References
    ----------
    [1] Attenuation due to clouds and fog:
    https://www.itu.int/rec/R-REC-P.840/en
    """
    f = prepare_quantity(f, u.GHz, "Frequency")
    T = prepare_quantity(T, u.deg_C, "Temperature")
    return __model.specific_attenuation_coefficients(f, T)


def columnar_content_reduced_liquid(lat: NumberLike, lon: NumberLike, p: NumberLike) -> u.Quantity:
    """
    Compute the total columnar content of reduced cloud liquid water.

    A method to compute the total columnar content of reduced cloud liquid
    water, Lred (kg/m^2), exceeded for p% of the average year. In ITU-R
    P.840-1, where no global digital maps exist, the default estimate of
    0.5 kg/m^2 (0.5 g/m^3 over a 1 km cloud thickness) is returned. In ITU-R
    P.840-2 and P.840-3, this function raises ``NotImplementedError`` because
    the 1.5 deg x 1.5 deg digital maps (``WREDPxx.TXT``) are no longer
    publicly distributed by the ITU Radiocommunication Bureau.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number or Quantity
        Percentage of time of the average year exceeded (%).

    Returns
    -------
    Lred : Quantity
        Total columnar content of reduced cloud liquid water, Lred (kg/m^2),
        exceeded for p% of the average year.

    References
    ----------
    [1] Attenuation due to clouds and fog:
    https://www.itu.int/rec/R-REC-P.840/en
    """
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    type_output = get_input_type(lon) if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0 else get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    p = prepare_quantity(p, u.percent, "Exceedance probability")
    val = __model.columnar_content_reduced_liquid(lat_arr, lon_arr, p)
    return prepare_output_array(val, type_output) * u.kg / u.m**2


def cloud_attenuation(
    lat: NumberLike, lon: NumberLike, el: NumberLike, f: NumberLike, p: NumberLike, Lred: NumberLike | None = None
) -> u.Quantity:
    r"""
    Compute the cloud attenuation along a slant path.

    A method to estimate the attenuation due to clouds along slant paths for
    a given probability. If local measured data of the total columnar content
    of cloud liquid water reduced to a temperature of 273.15 K, Lred, is
    available from other sources (e.g., from ground radiometric measurements,
    Earth observation products, or meteorological numerical products), that
    value should be used directly.

    The value of the cloud attenuation is computed as:

    .. math::

      A=\frac{L_{red}(\text{lat}, \text{lon}, p, T) \cdot K_l(f, T)}{\sin(\text{el})}

    where:

        * :math:`L_{red}` : total columnar content of liquid water reduced to a
          temperature of 273.15 K (kg/m^2);
        * :math:`K_l` : specific attenuation coefficient ((dB/km)/(g/m^3));
        * :math:`el` : path elevation angle (deg);
        * :math:`f` : frequency (GHz);
        * :math:`p` : percentage of time of the average year exceeded (%);
        * :math:`T` : temperature (K), equal to 273.15 K.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    el : number, sequence, or numpy.ndarray
        Elevation angle of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    p : number or Quantity
        Percentage of time of the average year exceeded (%).
    Lred : number or Quantity, optional
        Total columnar content of reduced cloud liquid water (kg/m^2). If
        None, it is estimated from the ITU-R P.840 digital maps (P.840-4 and
        later) or defaults to 0.5 kg/m^2 (P.840-1). For P.840-2 and P.840-3,
        ``Lred`` must be provided explicitly.

    Returns
    -------
    A : Quantity
        Cloud attenuation, A (dB), exceeded for p% of the average year.

    References
    ----------
    [1] Attenuation due to clouds and fog:
    https://www.itu.int/rec/R-REC-P.840/en
    """
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    type_output = get_input_type(lon) if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0 else get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")
    p = prepare_quantity(p, u.percent, "Exceedance probability")
    Lred = prepare_quantity(Lred, u.kg / u.m**2, "Total columnar contents of reduced cloud liquid water.")
    val = __model.cloud_attenuation(lat_arr, lon_arr, el, f, p, Lred)

    # The values of attenuation cannot be negative. The ITU models end up
    # giving out negative values for certain inputs
    val = np.where(val < 0, 0.0, val)

    return prepare_output_array(val, type_output) * u.dB


def cloud_attenuation_lognormal(lat: NumberLike, lon: NumberLike, el: NumberLike, f: NumberLike, p: NumberLike) -> u.Quantity:
    r"""
    Compute cloud attenuation using the log-normal approximation (P.840-4 and later).

    Uses the log-normal distribution parameters (mL, sL, PL) from the digital
    maps to estimate cloud attenuation at a given exceedance probability.
    Raises ``NotImplementedError`` for ITU-R P.840-1 through P.840-3, which
    do not include the log-normal approximation.

    The value of the cloud attenuation is:

    .. math::

      A_c(f,p) = \frac{K_L(f) \cdot e^{m_L + \sigma_L Q^{-1}(p/P_L)}}{\sin(\theta)}
      \quad \text{for } p < P_L

    and zero otherwise. :math:`Q^{-1}(x)` is the inverse standard normal CCDF
    as defined in Recommendation ITU-R P.1057.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    el : number, sequence, or numpy.ndarray
        Elevation angle of the receiver points (deg).
    f : number or Quantity
        Frequency (GHz).
    p : number or Quantity
        Exceedance probability (%).

    Returns
    -------
    Ac : Quantity
        Cloud attenuation, Ac (dB), from the log-normal approximation.

    References
    ----------
    [1] Attenuation due to clouds and fog:
    https://www.itu.int/rec/R-REC-P.840/en
    """
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    type_output = get_input_type(lon) if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0 else get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    with np.errstate(invalid="ignore"):
        lon_arr = np.mod(lon_arr, 360)
    el = prepare_quantity(el, u.deg, "Elevation angle")
    f = prepare_quantity(f, u.GHz, "Frequency")
    p = prepare_quantity(p, u.percent, "Exceedance probability")
    val = __model.cloud_attenuation_lognormal(lat_arr, lon_arr, el, f, p)
    val = np.where(val < 0, 0.0, val)
    return prepare_output_array(val, type_output) * u.dB


def lognormal_approximation_coefficient(lat: NumberLike, lon: NumberLike) -> tuple[u.Quantity, u.Quantity, u.Quantity]:
    r"""
    Total columnar content of cloud liquid water distribution coefficients.

    The annual statistics of the total columnar content of reduced cloud
    liquid water can be approximated by a log-normal distribution (available
    in ITU-R P.840-4 and later; raises ``NotImplementedError`` for ITU-R
    P.840-1 through P.840-3).
    This function computes the coefficients for the mean, :math:`m`,
    standard deviation, :math:`\sigma`, and probability of non-zero reduced
    total columnar content of cloud liquid water, :math:`P_{clw}`, for the
    log-normal distribution.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).

    Returns
    -------
    m : Quantity
        Mean of the log-normal distribution.
    sigma : Quantity
        Standard deviation of the log-normal distribution.
    Pclw : Quantity
        Probability of cloud liquid water of the log-normal distribution.

    References
    ----------
    [1] Attenuation due to clouds and fog:
    https://www.itu.int/rec/R-REC-P.840/en
    """
    lat_val = prepare_quantity(lat, u.deg, "Latitude")
    lon_val = prepare_quantity(lon, u.deg, "Longitude")
    type_output = get_input_type(lon) if np.ndim(lat_val) == 0 and np.ndim(lon_val) > 0 else get_input_type(lat)
    lat_arr, lon_arr = np.broadcast_arrays(prepare_input_array(lat_val), prepare_input_array(lon_val))
    lon_arr = np.mod(lon_arr, 360)
    val = __model.lognormal_approximation_coefficient(lat_arr, lon_arr)
    u_adim = u.dimensionless_unscaled
    return (
        prepare_output_array(val[0], type_output) * u_adim,
        prepare_output_array(val[1], type_output) * u_adim,
        prepare_output_array(val[2], type_output) * u_adim,
    )
