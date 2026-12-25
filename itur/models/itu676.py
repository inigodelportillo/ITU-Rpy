from __future__ import annotations

import warnings

import numpy as np
from astropy import units as u

from itur._typing import ApproximationMode, NumberLike
from itur.models import itu2145
from itur.models.itu453 import radio_refractive_index
from itur.models.itu835 import standard_pressure, standard_temperature, standard_water_vapour_density
from itur.models.itu836 import surface_water_vapour_density, total_water_vapour_content
from itur.models.itu1511 import topographic_altitude
from itur.utils import dataset_dir, get_input_type, load_data, prepare_input_array, prepare_output_array, prepare_quantity


def __gamma0_exact__(self, f, p, rho, T, *, use_pe_in_debye=True, skip_60ghz_above_118=False):
    # T in Kelvin
    # e : water vapour partial pressure in hPa (total barometric pressure
    # ptot = p + e)
    theta = 300 / T
    e = rho * T / 216.7

    idx = slice(37, None) if (skip_60ghz_above_118 and f > 118.75) else slice(None)
    f_ox = self.f_ox[idx]
    a1 = self.a1[idx]
    a2 = self.a2[idx]
    a3 = self.a3[idx]
    a4 = self.a4[idx]
    a5 = self.a5[idx]
    a6 = self.a6[idx]

    D_f_ox = a3 * 1e-4 * (p * (theta ** (0.8 - a4)) + 1.1 * e * theta)

    D_f_ox = np.sqrt(D_f_ox**2 + 2.25e-6)

    delta_ox = (a5 + a6 * theta) * 1e-4 * (p + e) * theta**0.8

    F_i_ox = (
        f
        / f_ox
        * (
            (D_f_ox - delta_ox * (f_ox - f)) / ((f_ox - f) ** 2 + D_f_ox**2)
            + (D_f_ox - delta_ox * (f_ox + f)) / ((f_ox + f) ** 2 + D_f_ox**2)
        )
    )

    Si_ox = a1 * 1e-7 * p * theta**3 * np.exp(a2 * (1 - theta))

    N_pp_ox = Si_ox * F_i_ox

    if p == 0:
        return 0.0

    d_pressure = (p + e) if use_pe_in_debye else p
    d = 5.6e-4 * d_pressure * theta**0.8

    N_d_pp = f * p * theta**2 * (6.14e-5 / (d * (1 + (f / d) ** 2)) + 1.4e-12 * p * theta**1.5 / (1 + 1.9e-5 * f**1.5))

    N_pp = N_pp_ox.sum() + N_d_pp

    gamma = 0.1820 * f * N_pp  # Eq. 1 [dB/km]
    return gamma


def __gammaw_exact__(self, f, p, rho, T):
    # T in Kelvin
    # e : water vapour partial pressure in hPa (total barometric pressure
    # ptot = p + e)
    theta = 300 / T
    e = rho * T / 216.7

    f_wv = self.f_wv

    D_f_wv = self.b3 * 1e-4 * (p * theta**self.b4 + self.b5 * e * theta**self.b6)

    D_f_wv = 0.535 * D_f_wv + np.sqrt(0.217 * D_f_wv**2 + 2.1316e-12 * f_wv**2 / theta)

    F_i_wv = f / f_wv * ((D_f_wv) / ((f_wv - f) ** 2 + D_f_wv**2) + (D_f_wv) / ((f_wv + f) ** 2 + D_f_wv**2))

    Si_wv = self.b1 * 1e-1 * e * theta**3.5 * np.exp(self.b2 * (1 - theta))

    N_pp_wv = Si_wv * F_i_wv

    N_pp = N_pp_wv.sum()

    gamma = 0.1820 * f * N_pp  # Eq. 1 [dB/km]
    return gamma


def _slant_exact_layers(h):
    """Build ITU-R P.676 Annex 1 exponential layers starting at altitude h."""
    delta_h = 0.0001 * np.exp(np.arange(0, 922) / 100.0)
    h_n = 0.0001 * ((np.exp(np.arange(0, 922) / 100.0) - 1.0) / (np.exp(1.0 / 100.0) - 1.0))
    if h is not None:
        h_start = float(np.asarray(h).item())
        if h_start > 0.0:
            h_top = h_n + delta_h
            mask = h_top > h_start
            h_n = h_n[mask]
            h_top = h_top[mask]
            if len(h_n) > 0:
                h_n[0] = max(h_n[0], h_start)
                delta_h = h_top - h_n
            else:
                delta_h = np.empty(0, dtype=float)
    return h_n, delta_h


class __ITU676__:
    """Attenuation by atmospheric gases.

    Available versions include:

       * P.676-0 (1990-05) (Superseded)
       * P.676-1 (1992-03) (Superseded)
       * P.676-2 (1995-10) (Superseded)
       * P.676-3 (1997-08) (Superseded)
       * P.676-4 (1999-10) (Superseded)
       * P.676-5 (2001-02) (Superseded)
       * P.676-6 (2005-03) (Superseded)
       * P.676-7 (2007-02) (Superseded)
       * P.676-8 (2009-10) (Superseded)
       * P.676-9 (2012-02) (Superseded)
       * P.676-10 (2013-09) (Superseded)
       * P.676-11 (2016-09) (Superseded)
       * P.676-12 (2019-08) (Superseded)
       * P.676-13 (2022-08) (Current version)

    """

    # This is an abstract class that contains an instance to a version of the
    # ITU-R P.676 recommendation.

    def __init__(self, version=13):
        if version == 13:
            self.instance = _ITU676_13_()
        elif version == 12:
            self.instance = _ITU676_12_()
        elif version == 11:
            self.instance = _ITU676_11_()
        elif version == 10:
            self.instance = _ITU676_10_()
        elif version == 9:
            self.instance = _ITU676_9_()
        elif version == 8:
            self.instance = _ITU676_8_()
        elif version == 7:
            self.instance = _ITU676_7_()
        elif version == 6:
            self.instance = _ITU676_6_()
        elif version == 5:
            self.instance = _ITU676_5_()
        elif version == 4:
            self.instance = _ITU676_4_()
        elif version == 3:
            self.instance = _ITU676_3_()
        elif version == 2:
            self.instance = _ITU676_2_()
        elif version == 1:
            self.instance = _ITU676_1_()
        elif version == 0:
            self.instance = _ITU676_0_()
        else:
            raise ValueError(f"Version {version} is not implemented for the ITU-R P.676 model.")

    @property
    def __version__(self):
        return self.instance.__version__

    def gaseous_attenuation_terrestrial_path(self, r, f, el, rho, P, T, mode):
        # Abstract method to compute the gaseous attenuation over a
        # terrestrial path
        fcn = np.vectorize(self.instance.gaseous_attenuation_terrestrial_path)
        return fcn(r, f, el, rho, P, T, mode)

    def gaseous_attenuation_inclined_path(self, f, el, rho, P, T, h1, h2, mode):
        # Abstract method to compute the gaseous attenuation over an inclined
        # path
        fcn = np.vectorize(self.instance.gaseous_attenuation_inclined_path)
        return fcn(f, el, rho, P, T, h1, h2, mode)

    def gaseous_attenuation_slant_path(
        self, f, el, rho, P, T, V_t, h=None, mode="approx", rho_mean=None, P_mean=None, T_mean=None
    ):
        # Abstract method to compute the gaseous attenuation over a slant path
        fcn = np.vectorize(self.instance.gaseous_attenuation_slant_path)
        if self.instance.__version__ >= 13:
            return fcn(f, el, rho, P, T, V_t, h, mode, rho_mean, P_mean, T_mean)
        return fcn(f, el, rho, P, T, V_t, h, mode)

    def slant_inclined_path_equivalent_height(self, f, P, rho, T):
        fcn = np.vectorize(self.instance.slant_inclined_path_equivalent_height, excluded=[0], otypes=[np.ndarray])
        return np.array(fcn(f, P, rho, T).tolist())

    def water_vapour_mass_absorption_coefficient(self, f, P, rho, T):
        if not hasattr(self.instance, "water_vapour_mass_absorption_coefficient"):
            raise NotImplementedError(
                "water_vapour_mass_absorption_coefficient is only available in ITU-R P.676-13 and later."
            )
        fcn = np.vectorize(self.instance.water_vapour_mass_absorption_coefficient)
        return fcn(f, P, rho, T)

    def zenit_water_vapour_attenuation(self, lat, lon, p, f, V_t=None, h=None, P=None, rho=None, T=None):
        # Abstract method to compute the water vapour attenuation over the
        # slant path
        if self.instance.__version__ < 3:
            raise NotImplementedError("zenit_water_vapour_attenuation is only available in ITU-R P.676-3 and later.")
        if self.instance.__version__ >= 13 or self.instance.__version__ <= 5:
            fcn = np.vectorize(
                self.instance.zenit_water_vapour_attenuation, excluded=[0, 1, 4, 5, 6, 7, 8], otypes=[np.ndarray]
            )
            return np.array(fcn(lat, lon, p, f, V_t, h, P, rho, T).tolist())
        fcn = np.vectorize(self.instance.zenit_water_vapour_attenuation, excluded=[0, 1, 4, 5], otypes=[np.ndarray])
        return np.array(fcn(lat, lon, p, f, V_t, h).tolist())

    def gamma_exact(self, f, p, rho, t):
        # Abstract method to compute the specific attenuation using the
        # line-by-line method
        fcn = np.vectorize(self.instance.gamma_exact)
        return fcn(f, p, rho, t)

    def gammaw_exact(self, f, p, rho, t):
        # Abstract method to compute the specific attenuation due to water
        # vapour
        fcn = np.vectorize(self.instance.gammaw_exact)
        return fcn(f, p, rho, t)

    def gamma0_exact(self, f, p, rho, t):
        # Abstract method to compute the specific attenuation due to dry
        # atmosphere
        fcn = np.vectorize(self.instance.gamma0_exact)
        return fcn(f, p, rho, t)

    def gammaw_approx(self, f, p, rho, t):
        # Abstract method to compute the specific attenuation due to water
        # vapour
        fcn = np.vectorize(self.instance.gammaw_approx)
        with np.errstate(invalid="ignore"):
            return fcn(f, p, rho, t)

    def gamma0_approx(self, f, p, rho, t):
        # Abstract method to compute the specific attenuation due to dry
        # atmosphere
        fcn = np.vectorize(self.instance.gamma0_approx)
        with np.errstate(invalid="ignore"):
            return fcn(f, p, rho, t)


class _ITU676_12_:
    _ox = load_data(dataset_dir / "676/v12_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]
    a6 = _ox[:, 6]

    _wv = load_data(dataset_dir / "676/v12_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    b4 = _wv[:, 4]
    b5 = _wv[:, 5]
    b6 = _wv[:, 6]
    del _ox, _wv

    # Coefficients in table 3
    t2_coeffs = [
        (0.1597, 118.750334),
        (0.1066, 368.498246),
        (0.1325, 424.763020),
        (0.1242, 487.249273),
        (0.0938, 715.392902),
        (0.1448, 773.839490),
        (0.1374, 834.145546),
    ]

    # Coefficients in table 4
    hw_coeffs = [
        (22.23508, 1.52, 2.56),
        (183.310087, 7.62, 10.2),
        (325.152888, 1.56, 2.7),
        (380.197353, 4.15, 5.7),
        (439.150807, 0.2, 0.91),
        (448.001085, 1.63, 2.46),
        (474.689092, 0.76, 2.22),
        (488.490108, 0.26, 2.49),
        (556.935985, 7.81, 10),
        (620.70087, 1.25, 2.35),
        (752.033113, 16.2, 20),
        (916.171582, 1.47, 2.58),
        (970.315022, 1.36, 2.44),
        (987.926764, 1.6, 1.86),
    ]

    def __init__(self):
        self.__version__ = 12
        self.year = 2019
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.676-12-201908-S/en"

    def gammaw_approx(self, f, p, rho, T):
        warnings.warn(
            "Recommendation ITU-R P.676-12 does not have an explicit "
            "method to approximate gamma_w. The exact method shall be "
            "used instead.",
            RuntimeWarning,
            stacklevel=2,
        )
        return self.gammaw_exact(f, p, rho, T)

    def gamma0_approx(self, f, p, rho, T):
        warnings.warn(
            "Recommendation ITU-R P.676-12 does not have an explicit "
            "method to approximate gamma_0. The exact method shall be "
            "used instead.",
            RuntimeWarning,
            stacklevel=2,
        )
        return self.gamma0_exact(f, p, rho, T)

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        return __gamma0_exact__(cls, f, p, rho, T)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        return __gammaw_exact__(cls, f, p, rho, T)

    @classmethod
    def gamma_exact(cls, f, p, rho, T):
        return cls.gamma0_exact(f, p, rho, T) + cls.gammaw_exact(f, p, rho, T)

    @classmethod
    def gaseous_attenuation_approximation(cls, f, el, rho, P, T):
        if np.any(f > 350):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in recommendation ITU-R P.676-12 "
                "is only recommended for frequencies below 350 GHz",
                RuntimeWarning,
                stacklevel=2,
            )

        if el is not None and (np.any(el < 5) or np.any(el > 90)):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in recommendation ITU-R P.676-12 "
                "is only recommended for elevation angles between "
                "5 and 90 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        # Water vapour attenuation (gammaw) computation as in Section 1 of
        # Annex 2 of [1]
        gamma0 = cls.gamma0_exact(f, P, rho, T)
        gammaw = cls.gammaw_exact(f, P, rho, T)

        return gamma0, gammaw

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho, T):
        """ """
        e = rho * T / 216.7
        rp = (P + e) / 1013.25

        # Eq. 31 - 34
        t1 = 5.1040 / (1 + 0.066 * rp**-2.3) * np.exp(-(((f - 59.7) / (2.87 + 12.4 * np.exp(-7.9 * rp))) ** 2))

        t2 = sum([(ci * np.exp(2.12 * rp)) / ((f - fi) ** 2 + 0.025 * np.exp(2.2 * rp)) for ci, fi in cls.t2_coeffs])

        t3 = 0.0114 * f / (1 + 0.14 * rp**-2.6) * (15.02 * f**2 - 1353 * f + 5.333e4) / (f**3 - 151.3 * f**2 + 9629 * f - 6803)

        A = 0.7832 + 0.00709 * (T - 273.15)

        # Eq. 30
        h0 = 6.1 * A / (1 + 0.17 * rp**-1.1) * (1 + t1 + t2 + t3)

        h0 = np.where(f < 70, np.minimum(h0, 10.7 * rp**0.3), h0)

        # Eq. 36 - 38
        A = 1.9298 - 0.04166 * (T - 273.15) + 0.0517 * rho
        B = 1.1674 - 0.00622 * (T - 273.15) + 0.0063 * rho
        sigmaw = 1.013 / (1 + np.exp(-8.6 * (rp - 0.57)))

        # Eq. 35 b
        hw = A + B * sum([(ai * sigmaw) / ((f - fi) ** 2 + bi * sigmaw) for fi, ai, bi in cls.hw_coeffs])
        return h0, hw

    @classmethod
    def gaseous_attenuation_terrestrial_path(cls, r, f, el, rho, P, T, mode="approx"):
        """ """
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, None, rho, P, T)
            return (gamma0 + gammaw) * r
        gamma = cls.gamma_exact(f, P, rho, T)
        return gamma * r

    @classmethod
    def gaseous_attenuation_slant_path(cls, f, el, rho, P, T, V_t=None, h=None, mode="approx"):
        """ """
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)

            h0, hw = cls.slant_inclined_path_equivalent_height(f, P, rho, T)

            # Use the zenit water-vapour method if the value of V_t is provided
            if V_t is not None:
                Aw = cls.zenit_water_vapour_attenuation(None, None, None, f, V_t, 0.0 if h is None else h)
            else:
                Aw = gammaw * hw

            A0 = gamma0 * h0
            return (A0 + Aw) / np.sin(np.deg2rad(el))

        h_n, delta_h = _slant_exact_layers(h)
        if len(h_n) == 0:
            return 0.0
        T_n = np.atleast_1d(standard_temperature(h_n).to(u.K).value)
        press_n = np.atleast_1d(standard_pressure(h_n).value)
        rho_n = np.atleast_1d(standard_water_vapour_density(h_n, rho_0=rho).value)

        e_n = rho_n * T_n / 216.7
        n_n = np.atleast_1d(radio_refractive_index(press_n - e_n, e_n, T_n).value)
        n_ratio = np.ones_like(n_n) if n_n.size <= 1 else n_n / np.pad(n_n[1:], (0, 1), mode="edge")
        r_n = 6371 + h_n

        b = np.pi / 2 - np.deg2rad(el)
        Agas = 0
        for t, press, rho_layer, r, delta, n_r in zip(T_n, press_n, rho_n, r_n, delta_h, n_ratio, strict=True):
            a = -r * np.cos(b) + 0.5 * np.sqrt(4 * r**2 * np.cos(b) ** 2 + 8 * r * delta + 4 * delta**2)  # Eq. 17
            a_cos_arg = np.clip((-(a**2) - 2 * r * delta - delta**2) / (2 * a * r + 2 * a * delta), -1, 1)
            # Eq. 18a
            alpha = np.pi - np.arccos(a_cos_arg)
            p_dry = press - rho_layer * t / 216.7
            gamma = cls.gamma_exact(f, p_dry, rho_layer, t)
            Agas += a * gamma  # Eq. 13
            b = np.arcsin(np.sin(alpha) * n_r)  # Eq. 19a

        return Agas

    @classmethod
    def gaseous_attenuation_inclined_path(cls, f, el, rho, P, T, h1, h2, mode="approx"):
        """ """
        if h1 > 10 or h2 > 10:
            raise ValueError(
                "Both the transmitter and the receiver must be at"
                "altitude of less than 10 km above the sea level."
                f"Current altitude Tx: {h1:.2f} km, Rx: {h2:.2f} km"
            )

        h_low, h_high = (h1, h2) if h1 <= h2 else (h2, h1)

        if mode == "approx":
            rho = rho * np.exp(h_low / 2)
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
        else:
            gamma0 = cls.gamma0_exact(f, P, rho, T)
            gammaw = cls.gammaw_exact(f, P, rho, T)

        h0, hw = cls.slant_inclined_path_equivalent_height(f, P, rho, T)

        if 5 < el <= 90:
            h0_p = h0 * (np.exp(-h_low / h0) - np.exp(-h_high / h0))
            hw_p = hw * (np.exp(-h_low / hw) - np.exp(-h_high / hw))
            return (gamma0 * h0_p + gammaw * hw_p) / np.sin(np.deg2rad(el))

        def F(x):
            return 1 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

        el1 = el
        Re = 8500  # TODO: change to ITU-R P 834
        el2 = np.rad2deg(np.arccos(np.clip(((Re + h_low) / (Re + h_high)) * np.cos(np.deg2rad(el1)), -1.0, 1.0)))

        def xi(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / h0)

        def xi_p(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / hw)

        def eq_33(h_num, h_den, el, x):
            return np.sqrt(Re + h_num) * F(x) * np.exp(-h_num / h_den) / np.cos(np.deg2rad(el))

        A = gamma0 * np.sqrt(h0) * (
            eq_33(h_low, h0, el1, xi(el1, h_low)) - eq_33(h_high, h0, el2, xi(el2, h_high))
        ) + gammaw * np.sqrt(hw) * (eq_33(h_low, hw, el1, xi_p(el1, h_low)) - eq_33(h_high, hw, el2, xi_p(el2, h_high)))
        return A

    @classmethod
    def zenit_water_vapour_attenuation(cls, lat, lon, p, f, V_t=None, h=None):
        f_ref = 20.6  # [GHz]
        p_ref = 845  # [hPa]

        if h is None:
            h = topographic_altitude(lat, lon).value

        if V_t is None:
            V_t = total_water_vapour_content(lat, lon, p, h).value

        V_t_arr = np.asarray(V_t, dtype=float)
        V_t_safe = np.where(V_t_arr > 0, V_t_arr, 1.0)
        rho_ref = V_t_safe / 2.38
        t_ref = np.maximum(14 * np.log(0.22 * V_t_safe / 2.38) + 3, -272.15)  # [Celsius]

        a = (
            0.2048 * np.exp(-(((f - 22.43) / 3.097) ** 2))
            + 0.2326 * np.exp(-(((f - 183.5) / 4.096) ** 2))
            + 0.2073 * np.exp(-(((f - 325) / 3.651) ** 2))
            - 0.1113
        )

        b = 8.741e4 * np.exp(-0.587 * f) + 312.2 * f ** (-2.38) + 0.723
        h = np.clip(h, 0, 4)

        gammaw_approx_vect = np.vectorize(cls.gammaw_exact)

        Aw_term1 = (
            0.0176
            * V_t_safe
            * gammaw_approx_vect(f, p_ref, rho_ref, t_ref + 273.15)
            / gammaw_approx_vect(f_ref, p_ref, rho_ref, t_ref + 273.15)
        )

        res = np.where(f <= 20, Aw_term1, Aw_term1 * (a * h**b + 1))
        return np.where(V_t_arr <= 0, 0.0, res)


class _ITU676_13_:
    _ox = load_data(dataset_dir / "676/v13_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]
    a6 = _ox[:, 6]

    _wv = load_data(dataset_dir / "676/v13_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    b4 = _wv[:, 4]
    b5 = _wv[:, 5]
    b6 = _wv[:, 6]
    del _ox, _wv

    # Part 1 coefficient data for oxygen equivalent height (Annex 2, Eq. 31)
    tmp_h0 = load_data(dataset_dir / "676/v13_h0_coefficients.txt", skip_header=1)
    _h0_freq = tmp_h0[:, 0]  # frequencies [GHz]
    _h0_a0 = tmp_h0[:, 1]  # a0 coefficients [km]
    _h0_b0 = tmp_h0[:, 2]  # b0 coefficients [km/K]
    _h0_c0 = tmp_h0[:, 3]  # c0 coefficients [km/hPa]
    _h0_d0 = tmp_h0[:, 4]  # d0 coefficients [km/(g/m^3)]

    # Part 2 coefficient data for water vapour mass absorption coefficient,
    # K_v (Annex 2, Eqs. 39 and 41)
    tmp_kv = load_data(dataset_dir / "676/v13_kv_coefficients.txt", skip_header=1)
    _kv_freq = tmp_kv[:, 0]  # frequencies [GHz]
    _kv_av = tmp_kv[:, 1]  # av coefficients [dB / (kg/m^2)]
    _kv_bv = tmp_kv[:, 2]  # bv coefficients [dB / ((kg/m^2)*(g/m^3))]
    _kv_cv = tmp_kv[:, 3]  # cv coefficients [dB / ((kg/m^2)*K)]
    _kv_dv = tmp_kv[:, 4]  # dv coefficients [dB / ((kg/m^2)*hPa)]

    # Table 4 coefficients for hw (Annex 2, Eq. 37)
    _hw_A = 5.6585e-5  # [km/GHz]
    _hw_B = 1.8348  # [km]
    _hw_line_coeffs = [
        (22.235080, 2.6846, 2.7649),
        (183.310087, 5.8905, 4.9219),
        (325.152888, 2.9810, 3.0748),
    ]

    def __init__(self):
        self.__version__ = 13
        self.year = 2022
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.676-13-202208-I/en"

    def gammaw_approx(self, f, p, rho, T):
        warnings.warn(
            "Recommendation ITU-R P.676-13 does not have an explicit "
            "method to approximate gamma_w. The exact method shall be "
            "used instead.",
            RuntimeWarning,
            stacklevel=2,
        )
        return self.gammaw_exact(f, p, rho, T)

    def gamma0_approx(self, f, p, rho, T):
        warnings.warn(
            "Recommendation ITU-R P.676-13 does not have an explicit "
            "method to approximate gamma_0. The exact method shall be "
            "used instead.",
            RuntimeWarning,
            stacklevel=2,
        )
        return self.gamma0_exact(f, p, rho, T)

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        return __gamma0_exact__(cls, f, p, rho, T)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        return __gammaw_exact__(cls, f, p, rho, T)

    @classmethod
    def gamma_exact(cls, f, p, rho, T):
        return cls.gamma0_exact(f, p, rho, T) + cls.gammaw_exact(f, p, rho, T)

    @classmethod
    def gaseous_attenuation_approximation(cls, f, el, rho, P, T):
        if np.any(f > 350):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in recommendation ITU-R P.676-13 "
                "is only recommended for frequencies below 350 GHz",
                RuntimeWarning,
                stacklevel=2,
            )

        if el is not None and (np.any(el < 5) or np.any(el > 90)):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in recommendation ITU-R P.676-13 "
                "is only recommended for elevation angles between "
                "5 and 90 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        gamma0 = cls.gamma0_exact(f, P, rho, T)
        gammaw = cls.gammaw_exact(f, P, rho, T)
        return gamma0, gammaw

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho, T):
        """
        Compute oxygen (h0) and water vapour (hw) equivalent heights
        for P.676-13 Annex 2.

        h0: Eq. 31 — linearly interpolated from Part 1 data file
            h0 = a0(f) + b0(f)*T + c0(f)*P + d0(f)*rho
        hw: Eq. 37 — analytical formula using Table 4 coefficients
            hw(f) = A*f + B + sum_i(ai / ((f - fi)^2 + bi))
        """
        # Oxygen equivalent height h0 (Eq. 31)
        # Eq. 31 uses total surface pressure Ps = P(dry) + e (water vapour)
        e = rho * T / 216.7
        Ps = P + e
        a0 = np.interp(f, cls._h0_freq, cls._h0_a0)
        b0 = np.interp(f, cls._h0_freq, cls._h0_b0)
        c0 = np.interp(f, cls._h0_freq, cls._h0_c0)
        d0 = np.interp(f, cls._h0_freq, cls._h0_d0)
        h0 = a0 + b0 * T + c0 * Ps + d0 * rho

        # Water vapour equivalent height hw (Eq. 37)
        hw = cls._hw_A * f + cls._hw_B + sum(ai / ((f - fi) ** 2 + bi) for fi, ai, bi in cls._hw_line_coeffs)
        return h0, hw

    @classmethod
    def gaseous_attenuation_terrestrial_path(cls, r, f, el, rho, P, T, mode="approx"):
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, None, rho, P, T)
            return (gamma0 + gammaw) * r
        gamma = cls.gamma_exact(f, P, rho, T)
        return gamma * r

    @classmethod
    def gaseous_attenuation_slant_path(
        cls, f, el, rho, P, T, V_t=None, h=None, mode="approx", rho_mean=None, P_mean=None, T_mean=None
    ):
        if rho_mean is None:
            rho_mean = rho
        if P_mean is None:
            P_mean = P
        if T_mean is None:
            T_mean = T

        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho_mean, P_mean, T_mean)

            h0, hw = cls.slant_inclined_path_equivalent_height(f, P, rho, T)

            if V_t is not None:
                Aw = cls.zenit_water_vapour_attenuation(None, None, None, f, V_t=V_t, h=h, P=P_mean, rho=rho_mean, T=T_mean)
            else:
                Aw = gammaw * hw

            A0 = gamma0 * h0
            return (A0 + Aw) / np.sin(np.deg2rad(el))

        h_n, delta_h = _slant_exact_layers(h)
        if len(h_n) == 0:
            return 0.0
        # Evaluate atmospheric profiles at layer mid-points (Annex 1)
        h_mid = h_n + delta_h / 2
        T_n = np.atleast_1d(standard_temperature(h_mid).to(u.K).value)
        press_n = np.atleast_1d(standard_pressure(h_mid).value)
        rho_n = np.atleast_1d(standard_water_vapour_density(h_mid, rho_0=rho).value)

        e_n = rho_n * T_n / 216.7
        n_n = np.atleast_1d(radio_refractive_index(press_n - e_n, e_n, T_n).value)
        n_ratio = np.ones_like(n_n) if n_n.size <= 1 else n_n / np.pad(n_n[1:], (0, 1), mode="edge")
        r_n = 6371 + h_n

        b = np.pi / 2 - np.deg2rad(el)
        Agas = 0
        for t, press, rho_layer, r, delta, n_r in zip(T_n, press_n, rho_n, r_n, delta_h, n_ratio, strict=True):
            a = -r * np.cos(b) + 0.5 * np.sqrt(4 * r**2 * np.cos(b) ** 2 + 8 * r * delta + 4 * delta**2)  # Eq. 17
            # Eq. 18b (replaces deprecated Eq. 18a from P.676-12)
            alpha = np.arcsin(np.clip((r / (r + delta)) * np.sin(b), -1, 1))
            # Use dry air pressure for specific attenuation (p = P_total - e)
            p_dry = press - rho_layer * t / 216.7
            gamma = cls.gamma_exact(f, p_dry, rho_layer, t)
            Agas += a * gamma  # Eq. 13
            b = np.arcsin(np.sin(alpha) * n_r)  # Eq. 19a

        return Agas

    @classmethod
    def gaseous_attenuation_inclined_path(cls, f, el, rho, P, T, h1, h2, mode="approx"):
        if h1 > 10 or h2 > 10:
            raise ValueError(
                "Both the transmitter and the receiver must be at"
                "altitude of less than 10 km above the sea level."
                f"Current altitude Tx: {h1:.2f} km, Rx: {h2:.2f} km"
            )

        h_low, h_high = (h1, h2) if h1 <= h2 else (h2, h1)

        if mode == "approx":
            rho = rho * np.exp(h_low / 2)
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
        else:
            gamma0 = cls.gamma0_exact(f, P, rho, T)
            gammaw = cls.gammaw_exact(f, P, rho, T)

        h0, hw = cls.slant_inclined_path_equivalent_height(f, P, rho, T)

        if 5 < el <= 90:
            h0_p = h0 * (np.exp(-h_low / h0) - np.exp(-h_high / h0))
            hw_p = hw * (np.exp(-h_low / hw) - np.exp(-h_high / hw))
            return (gamma0 * h0_p + gammaw * hw_p) / np.sin(np.deg2rad(el))

        def F(x):
            return 1 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

        el1 = el
        Re = 8500  # TODO: change to ITU-R P 834
        el2 = np.rad2deg(np.arccos(np.clip(((Re + h_low) / (Re + h_high)) * np.cos(np.deg2rad(el1)), -1.0, 1.0)))

        def xi(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / h0)

        def xi_p(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / hw)

        def eq_33(h_num, h_den, el, x):
            return np.sqrt(Re + h_num) * F(x) * np.exp(-h_num / h_den) / np.cos(np.deg2rad(el))

        A = gamma0 * np.sqrt(h0) * (
            eq_33(h_low, h0, el1, xi(el1, h_low)) - eq_33(h_high, h0, el2, xi(el2, h_high))
        ) + gammaw * np.sqrt(hw) * (eq_33(h_low, hw, el1, xi_p(el1, h_low)) - eq_33(h_high, hw, el2, xi_p(el2, h_high)))
        return A

    @classmethod
    def water_vapour_mass_absorption_coefficient(cls, f, P, rho, T):
        """
        Compute the water vapour mass absorption coefficient K_V
        (dB / (kg/m^2)) per ITU-R P.676-13 Annex 2 Eqs. 39 and 41:
            K_V(f, rho, T, P_s) = a_V(f) + b_V(f)*rho + c_V(f)*T + d_V(f)*P_s
        where P_s = P + e is total barometric surface pressure (hPa),
        P is dry air pressure (hPa), and e = rho * T / 216.7.
        """
        e = rho * T / 216.7
        Ps = P + e

        av = np.interp(f, cls._kv_freq, cls._kv_av)
        bv = np.interp(f, cls._kv_freq, cls._kv_bv)
        cv = np.interp(f, cls._kv_freq, cls._kv_cv)
        dv = np.interp(f, cls._kv_freq, cls._kv_dv)

        return av + bv * rho + cv * T + dv * Ps

    @classmethod
    def zenit_water_vapour_attenuation(cls, lat, lon, p, f, V_t=None, h=None, P=None, rho=None, T=None):
        if h is None and (V_t is None or rho is None or T is None or P is None):
            h = topographic_altitude(lat, lon).value
        if V_t is None:
            V_t = itu2145.total_water_vapour_content(lat, lon, p, h).value
        if rho is None:
            rho = itu2145.surface_water_vapour_density(lat, lon, "mean", h).value
        if T is None:
            T = itu2145.surface_temperature(lat, lon, "mean", h).value
        if P is None:
            # barometric_surface_pressure returns total barometric pressure Ps;
            # convert to dry air pressure so Ps = P + e inside K_V does not
            # double-count e
            Ps = itu2145.barometric_surface_pressure(lat, lon, "mean", h).value
            P = Ps - rho * T / 216.7

        kv = cls.water_vapour_mass_absorption_coefficient(f, P, rho, T)
        return np.where(np.asarray(V_t, dtype=float) <= 0, 0.0, kv * V_t)


class _ITU676_11_:
    _ox = load_data(dataset_dir / "676/v11_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]
    a6 = _ox[:, 6]

    _wv = load_data(dataset_dir / "676/v11_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    b4 = _wv[:, 4]
    b5 = _wv[:, 5]
    b6 = _wv[:, 6]
    del _ox, _wv

    idx_approx = np.zeros_like(b1, dtype=bool).squeeze()
    asterisk_rows = [0, 3, 4, 5, 7, 12, 20, 24, 34]
    idx_approx[np.array(asterisk_rows)] = True

    def __init__(self):
        self.__version__ = 11
        self.year = 2016
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.676-11-201609-S/en"

    @classmethod
    def gammaw_approx(cls, f, p, rho, T):
        # T in Kelvin
        # e : water vapour partial pressure in hPa (total barometric pressure
        # ptot = p + e)
        theta = 300 / T
        e = rho * T / 216.7

        f_wv = cls.f_wv[cls.idx_approx]
        b1 = cls.b1[cls.idx_approx]
        b2 = cls.b2[cls.idx_approx]
        b3 = cls.b3[cls.idx_approx]
        b4 = cls.b4[cls.idx_approx]
        b5 = cls.b5[cls.idx_approx]
        b6 = cls.b6[cls.idx_approx]

        D_f_wv = b3 * 1e-4 * (p * theta**b4 + b5 * e * theta**b6)

        F_i_wv = f / f_wv * ((D_f_wv) / ((f_wv - f) ** 2 + D_f_wv**2) + (D_f_wv) / ((f_wv + f) ** 2 + D_f_wv**2))

        Si_wv = b1 * 1e-1 * e * theta**3.5 * np.exp(b2 * (1 - theta))

        N_pp_wv = Si_wv * F_i_wv

        N_pp = N_pp_wv.sum()

        gamma = 0.1820 * f * N_pp  # Eq. 1 [dB/km]
        return gamma

    @classmethod
    def gamma0_approx(cls, f, p, rho, T):
        # T in Kelvin
        # e : water vapour partial pressure in hPa (total barometric pressure
        # ptot = p + e)
        theta = 300 / T
        e = rho * T / 216.7

        f_ox = cls.f_ox

        D_f_ox = cls.a3 * 1e-4 * (p * (theta ** (0.8 - cls.a4)) + 1.1 * e * theta)

        delta_ox = (cls.a5 + cls.a6 * theta) * 1e-4 * (p + e) * theta**0.8

        F_i_ox = (
            f
            / f_ox
            * (
                (D_f_ox - delta_ox * (f_ox - f)) / ((f_ox - f) ** 2 + D_f_ox**2)
                + (D_f_ox - delta_ox * (f_ox + f)) / ((f_ox + f) ** 2 + D_f_ox**2)
            )
        )

        Si_ox = cls.a1 * 1e-7 * p * theta**3 * np.exp(cls.a2 * (1 - theta))

        N_pp_ox = Si_ox * F_i_ox

        if p == 0:
            return 0.0
        d = 5.6e-4 * (p + e) * theta**0.8

        N_d_pp = f * p * theta**2 * (6.14e-5 / (d * (1 + (f / d) ** 2)) + 1.4e-12 * p * theta**1.5 / (1 + 1.9e-5 * f**1.5))

        N_pp = N_pp_ox.sum() + N_d_pp

        gamma = 0.1820 * f * N_pp  # Eq. 1 [dB/km]
        return gamma

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        return __gamma0_exact__(cls, f, p, rho, T)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        return __gammaw_exact__(cls, f, p, rho, T)

    @classmethod
    def gamma_exact(cls, f, p, rho, T):
        return cls.gamma0_exact(f, p, rho, T) + cls.gammaw_exact(f, p, rho, T)

    @classmethod
    def gaseous_attenuation_approximation(cls, f, el, rho, P, T):
        """
        T goes in Kelvin
        """
        if np.any(f > 350):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in recommendation ITU-R P.676-11 "
                "is only recommended for frequencies below 350 GHz",
                RuntimeWarning,
                stacklevel=2,
            )

        if el is not None and (np.any(el < 5) or np.any(el > 90)):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in recommendation ITU-R P.676-11 "
                "is only recommended for elevation angles between "
                "5 and 90 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        # Water vapour attenuation (gammaw) computation as in Section 1 of
        # Annex 2 of [1]
        gamma0 = cls.gamma0_approx(f, P, rho, T)
        gammaw = cls.gammaw_approx(f, P, rho, T)

        return gamma0, gammaw

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho=None, T=None):
        """ """
        rp = P / 1013.25
        t1 = 4.64 / (1 + 0.066 * rp**-2.3) * np.exp(-(((f - 59.7) / (2.87 + 12.4 * np.exp(-7.9 * rp))) ** 2))
        t2 = (0.14 * np.exp(2.12 * rp)) / ((f - 118.75) ** 2 + 0.031 * np.exp(2.2 * rp))
        t3 = (
            0.0114
            / (1 + 0.14 * rp**-2.6)
            * f
            * (-0.0247 + 0.0001 * f + 1.61e-6 * f**2)
            / (1 - 0.0169 * f + 4.1e-5 * f**2 + 3.2e-7 * f**3)
        )

        h0 = 6.1 / (1 + 0.17 * rp**-1.1) * (1 + t1 + t2 + t3)

        h0 = np.where(f < 70, np.minimum(h0, 10.7 * rp**0.3), h0)

        sigmaw = 1.013 / (1 + np.exp(-8.6 * (rp - 0.57)))
        hw = 1.66 * (
            1
            + (1.39 * sigmaw) / ((f - 22.235) ** 2 + 2.56 * sigmaw)
            + (3.37 * sigmaw) / ((f - 183.31) ** 2 + 4.69 * sigmaw)
            + (1.58 * sigmaw) / ((f - 325.1) ** 2 + 2.89 * sigmaw)
        )

        return h0, hw

    @classmethod
    def gaseous_attenuation_terrestrial_path(cls, r, f, el, rho, P, T, mode="approx"):
        """ """
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, None, rho, P, T)
            return (gamma0 + gammaw) * r
        gamma = cls.gamma_exact(f, P, rho, T)
        return gamma * r

    @classmethod
    def gaseous_attenuation_slant_path(cls, f, el, rho, P, T, V_t=None, h=None, mode="approx"):
        """ """
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)

            e = rho * T / 216.7
            h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

            # Use the zenit water-vapour method if the value of V_t is provided
            if V_t is not None:
                Aw = cls.zenit_water_vapour_attenuation(None, None, None, f, V_t, 0.0 if h is None else h)
            else:
                Aw = gammaw * hw

            A0 = gamma0 * h0
            return (A0 + Aw) / np.sin(np.deg2rad(el))

        h_n, delta_h = _slant_exact_layers(h)
        if len(h_n) == 0:
            return 0.0
        T_n = np.atleast_1d(standard_temperature(h_n).to(u.K).value)
        press_n = np.atleast_1d(standard_pressure(h_n).value)
        rho_n = np.atleast_1d(standard_water_vapour_density(h_n, rho_0=rho).value)

        e_n = rho_n * T_n / 216.7
        n_n = np.atleast_1d(radio_refractive_index(press_n - e_n, e_n, T_n).value)
        n_ratio = np.ones_like(n_n) if n_n.size <= 1 else n_n / np.pad(n_n[1:], (0, 1), mode="edge")
        r_n = 6371 + h_n

        b = np.pi / 2 - np.deg2rad(el)
        Agas = 0
        for t, press, rho_layer, r, delta, n_r in zip(T_n, press_n, rho_n, r_n, delta_h, n_ratio, strict=True):
            a = -r * np.cos(b) + 0.5 * np.sqrt(4 * r**2 * np.cos(b) ** 2 + 8 * r * delta + 4 * delta**2)  # Eq. 17
            a_cos_arg = np.clip((-(a**2) - 2 * r * delta - delta**2) / (2 * a * r + 2 * a * delta), -1, 1)
            # Eq. 18
            alpha = np.pi - np.arccos(a_cos_arg)
            p_dry = press - rho_layer * t / 216.7
            gamma = cls.gamma_exact(f, p_dry, rho_layer, t)
            Agas += a * gamma  # Eq. 20
            b = np.arcsin(np.sin(alpha) * n_r)  # Eq. 19

        return Agas

    @classmethod
    def gaseous_attenuation_inclined_path(cls, f, el, rho, P, T, h1, h2, mode="approx"):
        """ """
        if h1 > 10 or h2 > 10:
            raise ValueError(
                "Both the transmitter and the receiver must be at"
                "altitude of less than 10 km above the sea level."
                f"Current altitude Tx: {h1:.2f} km, Rx: {h2:.2f} km"
            )

        h_low, h_high = (h1, h2) if h1 <= h2 else (h2, h1)

        if mode == "approx":
            rho = rho * np.exp(h_low / 2)
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
        else:
            gamma0 = cls.gamma0_exact(f, P, rho, T)
            gammaw = cls.gammaw_exact(f, P, rho, T)

        e = rho * T / 216.7
        h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

        if 5 < el <= 90:
            h0_p = h0 * (np.exp(-h_low / h0) - np.exp(-h_high / h0))
            hw_p = hw * (np.exp(-h_low / hw) - np.exp(-h_high / hw))
            return (gamma0 * h0_p + gammaw * hw_p) / np.sin(np.deg2rad(el))

        def F(x):
            return 1 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

        el1 = el
        Re = 8500  # TODO: change to ITU-R P 834
        el2 = np.rad2deg(np.arccos(np.clip(((Re + h_low) / (Re + h_high)) * np.cos(np.deg2rad(el1)), -1.0, 1.0)))

        def xi(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / h0)

        def xi_p(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / hw)

        def eq_33(h_num, h_den, el, x):
            return np.sqrt(Re + h_num) * F(x) * np.exp(-h_num / h_den) / np.cos(np.deg2rad(el))

        A = gamma0 * np.sqrt(h0) * (
            eq_33(h_low, h0, el1, xi(el1, h_low)) - eq_33(h_high, h0, el2, xi(el2, h_high))
        ) + gammaw * np.sqrt(hw) * (eq_33(h_low, hw, el1, xi_p(el1, h_low)) - eq_33(h_high, hw, el2, xi_p(el2, h_high)))
        return A

    @classmethod
    def zenit_water_vapour_attenuation(cls, lat, lon, p, f, V_t=None, h=None):
        f_ref = 20.6  # [GHz]
        p_ref = 815  # [hPa]

        if h is None:
            h = topographic_altitude(lat, lon).value

        if V_t is None:
            V_t = total_water_vapour_content(lat, lon, p, h).value

        V_t_arr = np.asarray(V_t, dtype=float)
        V_t_safe = np.where(V_t_arr > 0, V_t_arr, 1.0)
        rho_ref = V_t_safe / 3.67
        t_ref = np.maximum(14 * np.log(0.22 * V_t_safe / 3.67) + 3, -272.15)  # [Celsius]

        a = (
            0.2048 * np.exp(-(((f - 22.43) / 3.097) ** 2))
            + 0.2326 * np.exp(-(((f - 183.5) / 4.096) ** 2))
            + 0.2073 * np.exp(-(((f - 325) / 3.651) ** 2))
            - 0.113
        )

        b = 8.741e4 * np.exp(-0.587 * f) + 312.2 * f ** (-2.38) + 0.723
        h = np.clip(h, 0, 4)

        gammaw_approx_vect = np.vectorize(cls.gammaw_approx)

        Aw_term1 = (
            0.0176
            * V_t_safe
            * gammaw_approx_vect(f, p_ref, rho_ref, t_ref + 273.15)
            / gammaw_approx_vect(f_ref, p_ref, rho_ref, t_ref + 273.15)
        )

        res = np.where(f <= 20, Aw_term1, Aw_term1 * (a * h**b + 1))
        return np.where(V_t_arr <= 0, 0.0, res)


class _ITU676_10_:
    _ox = load_data(dataset_dir / "676/v10_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]
    a6 = _ox[:, 6]

    _wv = load_data(dataset_dir / "676/v10_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    b4 = _wv[:, 4]
    b5 = _wv[:, 5]
    b6 = _wv[:, 6]
    del _ox, _wv

    def __init__(self):
        self.__version__ = 10
        self.year = 2013
        self.month = 9
        self.link = "https://www.itu.int/rec/R-REC-P.676-10-201309-S/en"

    @classmethod
    def gammaw_approx(cls, f, P, rho, T):
        rp = P / 1013
        rt = 288 / (T)
        eta1 = 0.955 * rp * rt**0.68 + 0.006 * rho
        eta2 = 0.735 * rp * rt**0.50 + 0.0353 * rt**4 * rho

        def g(f, fi):
            return 1 + ((f - fi) / (f + fi)) ** 2

        gammaw = (
            (
                (3.98 * eta1 * np.exp(2.23 * (1 - rt))) / ((f - 22.235) ** 2 + 9.42 * eta1**2) * g(f, 22.0)
                + (11.96 * eta1 * np.exp(0.70 * (1 - rt))) / ((f - 183.310) ** 2 + 11.14 * eta1**2)
                + (0.081 * eta1 * np.exp(6.44 * (1 - rt))) / ((f - 321.226) ** 2 + 6.29 * eta1**2)
                + (3.660 * eta1 * np.exp(1.60 * (1 - rt))) / ((f - 325.153) ** 2 + 9.22 * eta1**2)
                + (25.37 * eta1 * np.exp(1.09 * (1 - rt))) / ((f - 380.000) ** 2)
                + (17.40 * eta1 * np.exp(1.46 * (1 - rt))) / ((f - 448.000) ** 2)
                + (844.6 * eta1 * np.exp(0.17 * (1 - rt))) / ((f - 557.000) ** 2) * g(f, 557.0)
                + (290.0 * eta1 * np.exp(0.41 * (1 - rt))) / ((f - 752.000) ** 2) * g(f, 752.0)
                + (8.3328e4 * eta2 * np.exp(0.99 * (1 - rt))) / ((f - 1780.00) ** 2) * g(f, 1780.0)
            )
            * f**2
            * rt**2.5
            * rho
            * 1e-4
        )
        return gammaw

    @classmethod
    def gamma0_approx(cls, f, P, rho, T):
        if P == 0:
            return 0.0
        rp = P / 1013.0
        rt = 288.0 / (T)

        def phi(rp, rt, a, b, c, d):
            return rp**a * np.power(rt, b) * np.exp(c * (1 - rp) + d * (1 - rt))

        # Dry air attenuation (gamma0) computation as in Section 1 of Annex 2
        # of [1]
        delta = -0.00306 * phi(rp, rt, 3.211, -14.94, 1.583, -16.37)

        xi1 = phi(rp, rt, 0.0717, -1.8132, 0.0156, -1.6515)
        xi2 = phi(rp, rt, 0.5146, -4.6368, -0.1921, -5.7416)
        xi3 = phi(rp, rt, 0.3414, -6.5851, 0.2130, -8.5854)
        xi4 = phi(rp, rt, -0.0112, 0.0092, -0.1033, -0.0009)
        xi5 = phi(rp, rt, 0.2705, -2.7192, -0.3016, -4.1033)
        xi6 = phi(rp, rt, 0.2445, -5.9191, 0.0422, -8.0719)
        xi7 = phi(rp, rt, -0.1833, 6.5589, -0.2402, 6.131)

        gamma54 = 2.192 * phi(rp, rt, 1.8286, -1.9487, 0.4051, -2.8509)
        gamma58 = 12.59 * phi(rp, rt, 1.0045, 3.5610, 0.1588, 1.2834)
        gamma60 = 15.00 * phi(rp, rt, 0.9003, 4.1335, 0.0427, 1.6088)
        gamma62 = 14.28 * phi(rp, rt, 0.9886, 3.4176, 0.1827, 1.3429)
        gamma64 = 6.819 * phi(rp, rt, 1.4320, 0.6258, 0.3177, -0.5914)
        gamma66 = 1.908 * phi(rp, rt, 2.0717, -4.1404, 0.4910, -4.8718)

        def fcn_le_54():
            return (
                ((7.2 * rt**2.8) / (f**2 + 0.34 * rp**2 * rt**1.6) + (0.62 * xi3) / ((54 - f) ** (1.16 * xi1) + 0.83 * xi2))
                * f**2
                * rp**2
                * 1e-3
            )

        def fcn_le_60():
            return np.exp(
                np.log(gamma54) / 24.0 * (f - 58) * (f - 60)
                - np.log(gamma58) / 8.0 * (f - 54) * (f - 60)
                + np.log(gamma60) / 12.0 * (f - 54) * (f - 58)
            )

        def fcn_le_62():
            return gamma60 + (gamma62 - gamma60) * (f - 60) / 2.0

        def fcn_le_66():
            return np.exp(
                np.log(gamma62) / 8.0 * (f - 64) * (f - 66)
                - np.log(gamma64) / 4.0 * (f - 62) * (f - 66)
                + np.log(gamma66) / 8.0 * (f - 62) * (f - 64)
            )

        def fcn_le_120():
            return (
                (
                    3.02e-4 * rt**3.5
                    + (0.283 * rt**3.8) / ((f - 118.75) ** 2 + 2.91 * rp**2 * rt**1.6)
                    + (0.502 * xi6 * (1 - 0.0163 * xi7 * (f - 66))) / ((f - 66) ** (1.4346 * xi4) + 1.15 * xi5)
                )
                * f**2
                * rp**2
                * 1e-3
            )

        def fcn_rest():
            return (
                (3.02e-4) / (1 + 1.9e-5 * f**1.5) + (0.283 * rt**0.3) / ((f - 118.75) ** 2 + 2.91 * rp**2 * rt**1.6)
            ) * f**2 * rp**2 * rt**3.5 * 1e-3 + delta

        with np.errstate(invalid="ignore"):
            gamma0 = np.where(
                f <= 54,
                fcn_le_54(),
                np.where(
                    np.logical_and(54 < f, f <= 60),
                    fcn_le_60(),
                    np.where(
                        np.logical_and(60 < f, f <= 62),
                        fcn_le_62(),
                        np.where(
                            np.logical_and(62 < f, f <= 66),
                            fcn_le_66(),
                            np.where(np.logical_and(66 < f, f <= 120), fcn_le_120(), fcn_rest()),
                        ),
                    ),
                ),
            )

        return gamma0

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        return __gamma0_exact__(cls, f, p, rho, T)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        return __gammaw_exact__(cls, f, p, rho, T)

    @classmethod
    def gamma_exact(cls, f, p, rho, T):
        return cls.gamma0_exact(f, p, rho, T) + cls.gammaw_exact(f, p, rho, T)

    @classmethod
    def gaseous_attenuation_approximation(cls, f, el, rho, P, T):
        """
        T goes in Kelvin
        """
        if np.any(f > 350):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in Recommendation ITU-R P.676-10 "
                "is only recommended for frequencies below 350 GHz",
                RuntimeWarning,
                stacklevel=2,
            )

        if el is not None and (np.any(el < 5) or np.any(el > 90)):
            warnings.warn(
                "The approximated method to compute "
                "the gaseous attenuation in Recommendation ITU-R P.676-10 "
                "is only recommended for elevation angles between "
                "5 and 90 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        # Water vapour attenuation (gammaw) computation as in Section 1 of
        # Annex 2 of [1]
        gamma0 = cls.gamma0_approx(f, P, rho, T)
        gammaw = cls.gammaw_approx(f, P, rho, T)

        return gamma0, gammaw

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho=None, T=None):
        """ """
        rp = P / 1013.0
        t1 = (4.64) / (1 + 0.066 * rp**-2.3) * np.exp(-(((f - 59.7) / (2.87 + 12.4 * np.exp(-7.9 * rp))) ** 2))
        t2 = (0.14 * np.exp(2.21 * rp)) / ((f - 118.75) ** 2 + 0.031 * np.exp(2.2 * rp))
        t3 = (
            (0.0114)
            / (1 + 0.14 * rp**-2.6)
            * f
            * (-0.0247 + 0.0001 * f + 1.61e-6 * f**2)
            / (1 - 0.0169 * f + 4.1e-5 * f**2 + 3.2e-7 * f**3)
        )

        h0 = (6.1) / (1 + 0.17 * rp**-1.1) * (1 + t1 + t2 + t3)

        h0 = np.where(f < 70, np.minimum(h0, 10.7 * rp**0.3), h0)

        sigmaw = (1.013) / (1 + np.exp(-8.6 * (rp - 0.57)))
        hw = 1.66 * (
            1
            + (1.39 * sigmaw) / ((f - 22.235) ** 2 + 2.56 * sigmaw)
            + (3.37 * sigmaw) / ((f - 183.31) ** 2 + 4.69 * sigmaw)
            + (1.58 * sigmaw) / ((f - 325.1) ** 2 + 2.89 * sigmaw)
        )

        return h0, hw

    @classmethod
    def gaseous_attenuation_terrestrial_path(cls, r, f, el, rho, P, T, mode="approx"):
        """ """
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, None, rho, P, T)
            return (gamma0 + gammaw) * r
        gamma = cls.gamma_exact(f, P, rho, T)
        return gamma * r

    @classmethod
    def gaseous_attenuation_slant_path(cls, f, el, rho, P, T, V_t=None, h=None, mode="approx"):
        """ """
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
            e = rho * T / 216.7
            h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

            # Use the zenit water-vapour method if the value of V_t is provided
            if V_t is not None:
                Aw = cls.zenit_water_vapour_attenuation(None, None, None, f, V_t, 0.0 if h is None else h)
            else:
                Aw = gammaw * hw

            A0 = gamma0 * h0
            return (A0 + Aw) / np.sin(np.deg2rad(el))

        h_n, delta_h = _slant_exact_layers(h)
        if len(h_n) == 0:
            return 0.0
        T_n = np.atleast_1d(standard_temperature(h_n).to(u.K).value)
        press_n = np.atleast_1d(standard_pressure(h_n).value)
        rho_n = np.atleast_1d(standard_water_vapour_density(h_n, rho_0=rho).value)

        e_n = rho_n * T_n / 216.7
        n_n = np.atleast_1d(radio_refractive_index(press_n - e_n, e_n, T_n).value)
        n_ratio = np.ones_like(n_n) if n_n.size <= 1 else n_n / np.pad(n_n[1:], (0, 1), mode="edge")
        r_n = 6371 + h_n

        b = np.pi / 2 - np.deg2rad(el)
        Agas = 0
        for t, press, rho_layer, r, delta, n_r in zip(T_n, press_n, rho_n, r_n, delta_h, n_ratio, strict=True):
            a = -r * np.cos(b) + 0.5 * np.sqrt(4 * r**2 * np.cos(b) ** 2 + 8 * r * delta + 4 * delta**2)  # Eq. 17
            a_cos_arg = np.clip((-(a**2) - 2 * r * delta - delta**2) / (2 * a * r + 2 * a * delta), -1, 1)
            # Eq. 18
            alpha = np.pi - np.arccos(a_cos_arg)
            p_dry = press - rho_layer * t / 216.7
            gamma = cls.gamma_exact(f, p_dry, rho_layer, t)
            Agas += a * gamma  # Eq. 20
            b = np.arcsin(np.sin(alpha) * n_r)  # Eq. 19

        return Agas

    @classmethod
    def gaseous_attenuation_inclined_path(cls, f, el, rho, P, T, h1, h2, mode="approx"):
        """ """
        if h1 > 10 or h2 > 10:
            raise ValueError(
                "Both the transmitter and the receiver must be at"
                "altitude of less than 10 km above the sea level."
                f"Current altitude Tx: {h1:.2f} km, Rx: {h2:.2f} km"
            )

        h_low, h_high = (h1, h2) if h1 <= h2 else (h2, h1)

        if mode == "approx":
            rho = rho * np.exp(h_low / 2)
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
        else:
            gamma0 = cls.gamma0_exact(f, P, rho, T)
            gammaw = cls.gammaw_exact(f, P, rho, T)

        e = rho * T / 216.7
        h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

        if 5 < el <= 90:
            h0_p = h0 * (np.exp(-h_low / h0) - np.exp(-h_high / h0))
            hw_p = hw * (np.exp(-h_low / hw) - np.exp(-h_high / hw))
            return (gamma0 * h0_p + gammaw * hw_p) / np.sin(np.deg2rad(el))

        def F(x):
            return 1 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

        el1 = el
        Re = 8500  # TODO: change to ITU-R P 834
        el2 = np.rad2deg(np.arccos(np.clip(((Re + h_low) / (Re + h_high)) * np.cos(np.deg2rad(el1)), -1.0, 1.0)))

        def xi(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / h0)

        def xi_p(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / hw)

        def eq_33(h_num, h_den, el, x):
            return np.sqrt(Re + h_num) * F(x) * np.exp(-h_num / h_den) / np.cos(np.deg2rad(el))

        A = gamma0 * np.sqrt(h0) * (
            eq_33(h_low, h0, el1, xi(el1, h_low)) - eq_33(h_high, h0, el2, xi(el2, h_high))
        ) + gammaw * np.sqrt(hw) * (eq_33(h_low, hw, el1, xi_p(el1, h_low)) - eq_33(h_high, hw, el2, xi_p(el2, h_high)))
        return A

    @classmethod
    def zenit_water_vapour_attenuation(cls, lat, lon, p, f, V_t=None, h=None):
        f_ref = 20.6  # [GHz]
        p_ref = 780  # [hPa]
        if V_t is None:
            V_t = total_water_vapour_content(lat, lon, p, h).value
        V_t_arr = np.asarray(V_t, dtype=float)
        V_t_safe = np.where(V_t_arr > 0, V_t_arr, 1.0)
        rho_ref = V_t_safe / 4  # [g/m3]
        t_ref = np.maximum(14 * np.log(0.22 * V_t_safe / 4) + 3, -272.15)  # [Celsius]

        gammaw_approx_vect = np.vectorize(cls.gammaw_approx)
        res = (
            0.0173
            * V_t_safe
            * gammaw_approx_vect(f, p_ref, rho_ref, t_ref + 273)
            / gammaw_approx_vect(f_ref, p_ref, rho_ref, t_ref + 273)
        )
        return np.where(V_t_arr <= 0, 0.0, res)


class _ITU676_9_(_ITU676_10_):
    _ox = load_data(dataset_dir / "676/v9_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]
    a6 = _ox[:, 6]

    _wv = load_data(dataset_dir / "676/v9_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    b4 = _wv[:, 4]
    b5 = _wv[:, 5]
    b6 = _wv[:, 6]
    del _ox, _wv

    def __init__(self):
        self.__version__ = 9
        self.year = 2012
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.676-9-201202-S/en"

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        return __gamma0_exact__(cls, f, p, rho, T)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        return __gammaw_exact__(cls, f, p, rho, T)

    @classmethod
    def gamma_exact(cls, f, p, rho, T):
        return cls.gamma0_exact(f, p, rho, T) + cls.gammaw_exact(f, p, rho, T)


class _ITU676_8_(_ITU676_9_):
    _ver_label = "P.676-8"
    _skip_60ghz_above_118 = True

    def __init__(self):
        self.__version__ = 8
        self.year = 2009
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.676-8-200910-S/en"

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        # Eq. (9) uses dry air pressure p only; Annex 1 §1 omits 60 GHz complex for f > 118.75 GHz
        return __gamma0_exact__(cls, f, p, rho, T, use_pe_in_debye=False, skip_60ghz_above_118=cls._skip_60ghz_above_118)

    @classmethod
    def gaseous_attenuation_approximation(cls, f, el, rho, P, T):
        if np.any(f > 350):
            warnings.warn(
                "The approximated method to compute "
                f"the gaseous attenuation in Recommendation ITU-R {cls._ver_label} "
                "is only recommended for frequencies below 350 GHz",
                RuntimeWarning,
                stacklevel=2,
            )

        if el is not None and (np.any(el < 5) or np.any(el > 90)):
            warnings.warn(
                "The approximated method to compute "
                f"the gaseous attenuation in Recommendation ITU-R {cls._ver_label} "
                "is only recommended for elevation angles between "
                "5 and 90 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        gamma0 = cls.gamma0_approx(f, P, rho, T)
        gammaw = cls.gammaw_approx(f, P, rho, T)
        return gamma0, gammaw

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho=None, T=None):
        rp = P / 1013.0
        t1 = (4.64) / (1 + 0.066 * rp**-2.3) * np.exp(-(((f - 59.7) / (2.87 + 12.4 * np.exp(-7.9 * rp))) ** 2))
        t2 = (0.14 * np.exp(2.12 * rp)) / ((f - 118.75) ** 2 + 0.031 * np.exp(2.2 * rp))
        t3 = (
            (0.0114)
            / (1 + 0.14 * rp**-2.6)
            * f
            * (-0.0247 + 0.0001 * f + 1.61e-6 * f**2)
            / (1 - 0.0169 * f + 4.1e-5 * f**2 + 3.2e-7 * f**3)
        )

        h0 = (6.1) / (1 + 0.17 * rp**-1.1) * (1 + t1 + t2 + t3)
        h0 = np.where(f < 70, np.minimum(h0, 10.7 * rp**0.3), h0)

        sigmaw = (1.013) / (1 + np.exp(-8.6 * (rp - 0.57)))
        hw = 1.66 * (
            1
            + (1.39 * sigmaw) / ((f - 22.235) ** 2 + 2.56 * sigmaw)
            + (3.37 * sigmaw) / ((f - 183.31) ** 2 + 4.69 * sigmaw)
            + (1.58 * sigmaw) / ((f - 325.1) ** 2 + 2.89 * sigmaw)
        )
        return h0, hw


class _ITU676_7_(_ITU676_8_):
    _ver_label = "P.676-7"
    _skip_60ghz_above_118 = False

    def __init__(self):
        self.__version__ = 7
        self.year = 2007
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.676-7-200702-S/en"


class _ITU676_6_(_ITU676_7_):
    _ver_label = "P.676-6"
    # Table 2 row 26 is 841.053937 GHz in P.676-6 (corrected to 841.053973 in P.676-7)
    f_wv = _ITU676_7_.f_wv.copy()
    f_wv[25] = 841.053937

    def __init__(self):
        self.__version__ = 6
        self.year = 2005
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.676-6-200503-S/en"


class _ITU676_5_(_ITU676_6_):
    _ox = load_data(dataset_dir / "676/v2_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]
    a6 = _ox[:, 6]

    _wv = load_data(dataset_dir / "676/v2_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    b4 = _wv[:, 4]
    b5 = _wv[:, 5]
    b6 = _wv[:, 6]
    del _ox, _wv

    _ver_label = "P.676-5"
    _eta2_rt_exp = 0.8491
    _el_min_cosecant = 5.0
    _max_inclined_h = 2.0
    _has_low_el_slant_approx = False

    def __init__(self):
        self.__version__ = 5
        self.year = 2001
        self.month = 2
        self.link = "https://www.itu.int/rec/R-REC-P.676-5-200102-S/en"

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        # P.676-2..5 Annex 1 Eqs. (1)-(9): no Doppler broadening, dry p in delta,
        # d = 5.6e-4*(p + 1.1*e)*theta, nitrogen factor (1 - 1.2e-5*f^1.5)
        theta = 300.0 / T
        e = rho * T / 216.7
        f_ox = cls.f_ox

        D_f_ox = cls.a3 * 1e-4 * (p * (theta ** (0.8 - cls.a4)) + 1.1 * e * theta)
        delta_ox = (cls.a5 + cls.a6 * theta) * 1e-4 * p * theta**0.8

        F_i_ox = (
            f
            / f_ox
            * (
                (D_f_ox - delta_ox * (f_ox - f)) / ((f_ox - f) ** 2 + D_f_ox**2)
                + (D_f_ox - delta_ox * (f_ox + f)) / ((f_ox + f) ** 2 + D_f_ox**2)
            )
        )
        Si_ox = cls.a1 * 1e-7 * p * theta**3 * np.exp(cls.a2 * (1 - theta))
        N_pp_ox = Si_ox * F_i_ox

        if p == 0:
            return 0.0
        d = 5.6e-4 * (p + 1.1 * e) * theta
        N_d_pp = f * p * theta**2 * (6.14e-5 / (d * (1 + (f / d) ** 2)) + 1.4e-12 * (1 - 1.2e-5 * f**1.5) * p * theta**1.5)
        return 0.1820 * f * (N_pp_ox.sum() + N_d_pp)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        # P.676-2..5 Annex 1 Eqs. (1)-(6) and (10): no Doppler broadening + explicit wet continuum
        theta = 300.0 / T
        e = rho * T / 216.7
        f_wv = cls.f_wv

        D_f_wv = cls.b3 * 1e-4 * (p * theta**cls.b4 + cls.b5 * e * theta**cls.b6)
        F_i_wv = f / f_wv * (D_f_wv / ((f_wv - f) ** 2 + D_f_wv**2) + D_f_wv / ((f_wv + f) ** 2 + D_f_wv**2))
        Si_wv = cls.b1 * 1e-1 * e * theta**3.5 * np.exp(cls.b2 * (1 - theta))
        N_pp_wv = Si_wv * F_i_wv

        N_w_pp = f * (3.57 * theta**7.5 * e + 0.113 * p) * 1e-7 * e * theta**3
        return 0.1820 * f * (N_pp_wv.sum() + N_w_pp)

    @classmethod
    def gamma0_approx(cls, f, P, rho, T):
        # P.676-4/5 Annex 2 Eqs. (22a)-(22s)
        if P == 0:
            return 0.0
        rp = P / 1013.0
        rt = 288.0 / T

        g54_p = 2.128 * rp**1.4954 * rt ** (-1.6032) * np.exp(-2.5280 * (1 - rt))
        g54 = 2.136 * rp**1.4975 * rt ** (-1.5852) * np.exp(-2.5196 * (1 - rt))
        g57 = 9.984 * rp**0.9313 * rt**2.6732 * np.exp(0.8563 * (1 - rt))
        g60 = 15.42 * rp**0.8595 * rt**3.6178 * np.exp(1.1521 * (1 - rt))
        g63 = 10.63 * rp**0.9298 * rt**2.3284 * np.exp(0.6287 * (1 - rt))
        g66 = 1.944 * rp**1.6673 * rt ** (-3.3583) * np.exp(-4.1612 * (1 - rt))
        g66_p = 1.935 * rp**1.6657 * rt ** (-3.3714) * np.exp(-4.1643 * (1 - rt))

        eta1 = 6.7665 * rp ** (-0.5050) * rt**0.5106 * np.exp(1.5663 * (1 - rt)) - 1.0
        eta2 = 27.8843 * rp ** (-0.4908) * rt**cls._eta2_rt_exp * np.exp(0.5496 * (1 - rt)) - 1.0
        a = np.log(eta2 / eta1) / np.log(3.5)
        b = (4.0**a) / eta1

        xi1 = 6.9575 * rp ** (-0.3461) * rt**0.2535 * np.exp(1.3766 * (1 - rt)) - 1.0
        xi2 = 42.1309 * rp ** (-0.3068) * rt**1.2023 * np.exp(2.5147 * (1 - rt)) - 1.0
        c = np.log(xi2 / xi1) / np.log(3.5)
        d = (4.0**c) / xi1

        f_arr = np.asarray(f, dtype=float)

        def fcn_le_54():
            return (
                (7.34 * rp**2 * rt**3) / (f_arr**2 + 0.36 * rp**2 * rt**2) + (0.3429 * b * g54_p) / ((54.0 - f_arr) ** a + b)
            ) * (f_arr**2 * 1e-3)

        def fcn_54_66():
            N = np.where(f_arr <= 60.0, 0.0, -15.0)
            poly = (
                (54.0 ** (-N)) * np.log(g54) * (f_arr - 57.0) * (f_arr - 60.0) * (f_arr - 63.0) * (f_arr - 66.0) / 1944.0
                - (57.0 ** (-N)) * np.log(g57) * (f_arr - 54.0) * (f_arr - 60.0) * (f_arr - 63.0) * (f_arr - 66.0) / 486.0
                + (60.0 ** (-N)) * np.log(g60) * (f_arr - 54.0) * (f_arr - 57.0) * (f_arr - 63.0) * (f_arr - 66.0) / 324.0
                - (63.0 ** (-N)) * np.log(g63) * (f_arr - 54.0) * (f_arr - 57.0) * (f_arr - 60.0) * (f_arr - 66.0) / 486.0
                + (66.0 ** (-N)) * np.log(g66) * (f_arr - 54.0) * (f_arr - 57.0) * (f_arr - 60.0) * (f_arr - 63.0) / 1944.0
            )
            return np.exp(poly * (f_arr**N))

        def fcn_66_120():
            return (
                (0.2296 * d * g66_p) / ((f_arr - 66.0) ** c + d)
                + (0.286 * rp**2 * rt**3.8) / ((f_arr - 118.75) ** 2 + 2.97 * rp**2 * rt**1.6)
            ) * (f_arr**2 * 1e-3)

        def fcn_ge_120():
            return (
                3.02e-4 * rp**2 * rt**3.5
                + (1.5827 * rp**2 * rt**3) / ((f_arr - 66.0) ** 2)
                + (0.286 * rp**2 * rt**3.8) / ((f_arr - 118.75) ** 2 + 2.97 * rp**2 * rt**1.6)
            ) * (f_arr**2 * 1e-3)

        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(
                f_arr <= 54.0,
                fcn_le_54(),
                np.where(f_arr < 66.0, fcn_54_66(), np.where(f_arr < 120.0, fcn_66_120(), fcn_ge_120())),
            )

    @classmethod
    def gammaw_approx(cls, f, P, rho, T):
        # P.676-4/5 Annex 2 Eqs. (23a)-(23i)
        rp = P / 1013.0
        rt = 288.0 / T
        xi_w1 = 0.9544 * rp * rt**0.69 + 0.0061 * rho
        xi_w2 = 0.95 * rp * rt**0.64 + 0.0067 * rho
        xi_w3 = 0.9561 * rp * rt**0.67 + 0.0059 * rho
        xi_w4 = 0.9543 * rp * rt**0.68 + 0.0061 * rho
        xi_w5 = 0.955 * rp * rt**0.68 + 0.006 * rho

        g22 = 1.0 + ((f - 22.235) / (f + 22.235)) ** 2
        g557 = 1.0 + ((f - 557.0) / (f + 557.0)) ** 2
        g752 = 1.0 + ((f - 752.0) / (f + 752.0)) ** 2

        return (
            (
                3.13e-2 * rp * rt**2
                + 1.76e-3 * rho * rt**8.5
                + rt**2.5
                * (
                    (3.84 * xi_w1 * g22 * np.exp(2.23 * (1 - rt))) / ((f - 22.235) ** 2 + 9.42 * xi_w1**2)
                    + (10.48 * xi_w2 * np.exp(0.7 * (1 - rt))) / ((f - 183.31) ** 2 + 9.48 * xi_w2**2)
                    + (0.078 * xi_w3 * np.exp(6.4385 * (1 - rt))) / ((f - 321.226) ** 2 + 6.29 * xi_w3**2)
                    + (3.76 * xi_w4 * np.exp(1.6 * (1 - rt))) / ((f - 325.153) ** 2 + 9.22 * xi_w4**2)
                    + (26.36 * xi_w5 * np.exp(1.09 * (1 - rt))) / ((f - 380.0) ** 2)
                    + (17.87 * xi_w5 * np.exp(1.46 * (1 - rt))) / ((f - 448.0) ** 2)
                    + (883.7 * xi_w5 * g557 * np.exp(0.17 * (1 - rt))) / ((f - 557.0) ** 2)
                    + (302.6 * xi_w5 * g752 * np.exp(0.41 * (1 - rt))) / ((f - 752.0) ** 2)
                )
            )
            * f**2
            * rho
            * 1e-4
        )

    @classmethod
    def gaseous_attenuation_approximation(cls, f, el, rho, P, T):
        if np.any(f > 350):
            warnings.warn(
                "The approximated method to compute "
                f"the gaseous attenuation in Recommendation ITU-R {cls._ver_label} "
                "is only recommended for frequencies below 350 GHz",
                RuntimeWarning,
                stacklevel=2,
            )

        el_low_bound = 0.0 if cls._has_low_el_slant_approx else cls._el_min_cosecant
        if el is not None and (np.any(el < el_low_bound) or np.any(el > 90)):
            warnings.warn(
                "The approximated method to compute "
                f"the gaseous attenuation in Recommendation ITU-R {cls._ver_label} "
                f"is only recommended for elevation angles between "
                f"{int(el_low_bound)} and 90 degrees",
                RuntimeWarning,
                stacklevel=2,
            )

        gamma0 = cls.gamma0_approx(f, P, rho, T)
        gammaw = cls.gammaw_approx(f, P, rho, T)
        return gamma0, gammaw

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho=None, T=None):
        # P.676-4/5 Annex 2 Eqs. (25a)-(25d) and (26)
        f_arr = np.asarray(f, dtype=float)
        with np.errstate(invalid="ignore", divide="ignore"):
            h0_le_567 = (
                5.386
                - 3.32734e-2 * f_arr
                + 1.87185e-3 * f_arr**2
                - 3.52087e-5 * f_arr**3
                + 83.26 / ((f_arr - 60.0) ** 2 + 1.2)
            )
            h0_633_985 = f_arr * (0.039581 - 1.19751e-3 * f_arr + 9.14810e-6 * f_arr**2) / (
                1.0 - 0.028687 * f_arr + 2.07858e-4 * f_arr**2
            ) + 90.6 / ((f_arr - 60.0) ** 2)
            h0_ge_985 = 5.542 - 1.76414e-3 * f_arr + 3.05354e-6 * f_arr**2 + 6.815 / ((f_arr - 118.75) ** 2 + 0.321)

            h0 = np.where(
                f_arr <= 56.7,
                h0_le_567,
                np.where(f_arr < 63.3, 10.0, np.where(f_arr < 98.5, h0_633_985, h0_ge_985)),
            )

        hw = 1.65 * (
            1.0
            + 1.61 / ((f_arr - 22.23) ** 2 + 2.91)
            + 3.33 / ((f_arr - 183.3) ** 2 + 4.58)
            + 1.90 / ((f_arr - 325.1) ** 2 + 3.34)
        )
        return h0, hw

    @classmethod
    def gaseous_attenuation_slant_path(cls, f, el, rho, P, T, V_t=None, h=None, mode="approx"):
        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
            e = rho * T / 216.7
            h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

            if V_t is not None:
                Aw = cls.zenit_water_vapour_attenuation(None, None, None, f, V_t=V_t, h=h, P=P, rho=rho, T=T)
            else:
                Aw = gammaw * hw

            if cls._has_low_el_slant_approx and 0.0 <= el < cls._el_min_cosecant:
                Re = 8500.0
                el_rad = np.deg2rad(el)

                def F(x):
                    return 1.0 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

                xo = np.tan(el_rad) * np.sqrt(Re / h0)
                xw = np.tan(el_rad) * np.sqrt(Re / hw)
                gw_eff = Aw / hw if V_t is not None else gammaw
                return (np.sqrt(Re) / np.cos(el_rad)) * (gamma0 * np.sqrt(h0) * F(xo) + gw_eff * np.sqrt(hw) * F(xw))

            A0 = gamma0 * h0
            return (A0 + Aw) / np.sin(np.deg2rad(el))

        return super().gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=V_t, h=h, mode=mode)

    @classmethod
    def gaseous_attenuation_inclined_path(cls, f, el, rho, P, T, h1, h2, mode="approx"):
        if h1 > cls._max_inclined_h or h2 > cls._max_inclined_h:
            raise ValueError(
                "Both the transmitter and the receiver must be at "
                f"altitude of less than {cls._max_inclined_h:g} km above the sea level. "
                f"Current altitude Tx: {h1:.2f} km, Rx: {h2:.2f} km"
            )

        h_low, h_high = (h1, h2) if h1 <= h2 else (h2, h1)

        if mode == "approx":
            rho = rho * np.exp(h_low / 2)
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
        else:
            gamma0 = cls.gamma0_exact(f, P, rho, T)
            gammaw = cls.gammaw_exact(f, P, rho, T)

        e = rho * T / 216.7
        h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

        if cls._el_min_cosecant < el <= 90:
            h0_p = h0 * (np.exp(-h_low / h0) - np.exp(-h_high / h0))
            hw_p = hw * (np.exp(-h_low / hw) - np.exp(-h_high / hw))
            return (gamma0 * h0_p + gammaw * hw_p) / np.sin(np.deg2rad(el))

        def F(x):
            return 1 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

        el1 = el
        Re = 8500
        el2 = np.rad2deg(np.arccos(np.clip(((Re + h_low) / (Re + h_high)) * np.cos(np.deg2rad(el1)), -1.0, 1.0)))

        def xi(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / h0)

        def xi_p(eli, hi):
            return np.tan(np.deg2rad(eli)) * np.sqrt((Re + hi) / hw)

        def eq_33(h_num, h_den, el_ang, x):
            return np.sqrt(Re + h_num) * F(x) * np.exp(-h_num / h_den) / np.cos(np.deg2rad(el_ang))

        A = gamma0 * np.sqrt(h0) * (
            eq_33(h_low, h0, el1, xi(el1, h_low)) - eq_33(h_high, h0, el2, xi(el2, h_high))
        ) + gammaw * np.sqrt(hw) * (eq_33(h_low, hw, el1, xi_p(el1, h_low)) - eq_33(h_high, hw, el2, xi_p(el2, h_high)))
        return A

    @classmethod
    def zenit_water_vapour_attenuation(cls, lat, lon, p, f, V_t=None, h=None, P=None, rho=None, T=None):
        # P.676-3..5 Annex 2 §2.3: A_w(p) = V_t(p) * gamma_w(rho) / rho
        if V_t is None:
            V_t = total_water_vapour_content(lat, lon, p, h).value
        V_t_arr = np.asarray(V_t, dtype=float)
        if rho is None:
            rho = surface_water_vapour_density(lat, lon, 50.0, h).value if lat is not None and lon is not None else 7.5
        if P is None:
            P = 1013.0
        if T is None:
            T = 288.15
        rho_arr = np.asarray(rho, dtype=float)
        rho_safe = np.where(rho_arr > 0, rho_arr, 7.5)
        gammaw_approx_vect = np.vectorize(cls.gammaw_approx)
        gw = gammaw_approx_vect(f, P, rho_safe, T)
        return np.where(V_t_arr <= 0, 0.0, V_t_arr * gw / rho_safe)


class _ITU676_4_(_ITU676_5_):
    _ver_label = "P.676-4"
    # Literal printed Eq. (22o) exponent in P.676-4 (corrected to +0.8491 in P.676-5)
    _eta2_rt_exp = -0.8491
    _el_min_cosecant = 10.0
    _has_low_el_slant_approx = True

    def __init__(self):
        self.__version__ = 4
        self.year = 1999
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.676-4-199910-S/en"


class _ITU676_3_(_ITU676_4_):
    _ver_label = "P.676-3"
    _h0_gap_low = 50.0
    _h0_gap_high = 70.0

    def __init__(self):
        self.__version__ = 3
        self.year = 1997
        self.month = 8
        self.link = "https://www.itu.int/rec/R-REC-P.676-3-199708-S/en"

    @classmethod
    def gamma0_approx(cls, f, P, rho, T):
        # P.676-3 Annex 2 Eqs. (22a)-(22c)
        if P == 0:
            return 0.0
        rp = P / 1013.0
        rt = 288.0 / T
        f_arr = np.asarray(f, dtype=float)

        def eq22a(freq):
            return ((7.27 * rt) / (freq**2 + 0.351 * rp**2 * rt**2) + 7.5 / ((freq - 57.0) ** 2 + 2.44 * rp**2 * rt**5)) * (
                freq**2 * rp**2 * rt**2 * 1e-3
            )

        def eq22b(freq):
            return (
                2e-4 * rt**1.5 * (1.0 - 1.2e-5 * freq**1.5)
                + 4.0 / ((freq - 63.0) ** 2 + 1.5 * rp**2 * rt**5)
                + (0.28 * rt**2) / ((freq - 118.75) ** 2 + 2.84 * rp**2 * rt**2)
            ) * (freq**2 * rp**2 * rt**2 * 1e-3)

        g57 = eq22a(57.0)
        g63 = eq22b(63.0)
        eq22c = (
            ((f_arr - 60.0) * (f_arr - 63.0) / 18.0) * g57
            - 1.66 * rp**2 * rt**8.5 * (f_arr - 57.0) * (f_arr - 63.0)
            + ((f_arr - 57.0) * (f_arr - 60.0) / 18.0) * g63
        )
        return np.where(f_arr <= 57.0, eq22a(f_arr), np.where(f_arr >= 63.0, eq22b(f_arr), eq22c))

    @classmethod
    def gammaw_approx(cls, f, P, rho, T):
        # P.676-3 Annex 2 Eq. (23)
        if P == 0 and rho == 0:
            return 0.0
        rp = P / 1013.0
        rt = 288.0 / T
        f_arr = np.asarray(f, dtype=float)
        return (
            (
                3.27e-2 * rt
                + 1.67e-3 * rho * rt**7 / rp
                + 7.7e-4 * f_arr**0.5
                + 3.79 / ((f_arr - 22.235) ** 2 + 9.81 * rp**2 * rt)
                + (11.73 * rt) / ((f_arr - 183.31) ** 2 + 11.85 * rp**2 * rt)
                + (4.01 * rt) / ((f_arr - 325.153) ** 2 + 10.44 * rp**2 * rt)
            )
            * f_arr**2
            * rho
            * rp
            * rt
            * 1e-4
        )

    @classmethod
    def slant_inclined_path_equivalent_height(cls, f, P, rho=None, T=None):
        # P.676-1..3 equivalent heights (gap: 50-70 GHz in v3, 57-63 GHz in v0-v2)
        f_arr = np.asarray(f, dtype=float)
        in_gap = (f_arr >= cls._h0_gap_low) & (f_arr <= cls._h0_gap_high)
        if np.any(in_gap):
            warnings.warn(
                f"Equivalent dry-air height in Recommendation ITU-R {cls._ver_label} "
                f"is not defined in the {int(cls._h0_gap_low)}-{int(cls._h0_gap_high)} GHz "
                "oxygen band; use mode='exact' (Annex 1).",
                RuntimeWarning,
                stacklevel=2,
            )

        h0 = np.where(
            f_arr < cls._h0_gap_low,
            6.0,
            np.where(f_arr > cls._h0_gap_high, 6.0 + 40.0 / ((f_arr - 118.7) ** 2 + 1.0), np.nan),
        )
        # Clear-weather default hw0 = 1.6 km
        hw = 1.6 * (
            1.0 + 3.0 / ((f_arr - 22.2) ** 2 + 5.0) + 5.0 / ((f_arr - 183.3) ** 2 + 6.0) + 2.5 / ((f_arr - 325.4) ** 2 + 4.0)
        )
        return h0, hw


class _ITU676_2_(_ITU676_3_):
    _ver_label = "P.676-2"
    _h0_gap_low = 57.0
    _h0_gap_high = 63.0

    def __init__(self):
        self.__version__ = 2
        self.year = 1995
        self.month = 10
        self.link = "https://www.itu.int/rec/R-REC-P.676-2-199510-S/en"

    @classmethod
    def gamma0_approx(cls, f, P, rho, T):
        # P.676-1/2 §1 Eqs. (1a)-(1b) (Gibbins 1986) + -1%/degC window temperature correction from 15 degC
        f_arr = np.asarray(f, dtype=float)
        in_gap = (f_arr >= 57.0) & (f_arr <= 63.0)
        if np.any(in_gap):
            warnings.warn(
                f"Dry-air specific attenuation approximation in Recommendation ITU-R {cls._ver_label} "
                "is not defined in the 57-63 GHz band; use mode='exact' (Annex 1).",
                RuntimeWarning,
                stacklevel=2,
            )

        eq1a = (7.19e-3 + 6.09 / (f_arr**2 + 0.227) + 4.81 / ((f_arr - 57.0) ** 2 + 1.50)) * (f_arr**2 * 1e-3)
        eq1b = (3.79e-7 * f_arr + 0.265 / ((f_arr - 63.0) ** 2 + 1.59) + 0.028 / ((f_arr - 118.0) ** 2 + 1.47)) * (
            (f_arr + 198.0) ** 2 * 1e-3
        )
        gamma0_15c = np.where(f_arr < 57.0, eq1a, np.where(f_arr > 63.0, eq1b, np.nan))
        t_c = T - 273.15
        return gamma0_15c * (1.0 - 0.01 * (t_c - 15.0))

    @classmethod
    def gammaw_approx(cls, f, P, rho, T):
        # P.676-1/2 §1 Eq. (2) (Gibbins 1986) + -0.6%/degC window temperature correction from 15 degC
        f_arr = np.asarray(f, dtype=float)
        gammaw_15c = (
            0.050
            + 0.0021 * rho
            + 3.6 / ((f_arr - 22.2) ** 2 + 8.5)
            + 10.6 / ((f_arr - 183.3) ** 2 + 9.0)
            + 8.9 / ((f_arr - 325.4) ** 2 + 26.3)
        ) * (f_arr**2 * rho * 1e-4)
        t_c = T - 273.15
        return gammaw_15c * (1.0 - 0.006 * (t_c - 15.0))

    @classmethod
    def gaseous_attenuation_slant_path(cls, f, el, rho, P, T, V_t=None, h=None, mode="approx"):
        if mode == "approx":
            if V_t is not None:
                raise NotImplementedError(
                    "Slant-path water-vapour attenuation from integrated content V_t is only available "
                    "in ITU-R P.676-3 and later."
                )
            return super().gaseous_attenuation_slant_path(f, el, rho, P, T, V_t=None, h=h, mode="approx")

        # P.676-1/2 Annex 1 Eqs. (23)-(25): 1 km horizontal layers (0 to 100 km)
        h_start = 0.0 if h is None else max(0.0, float(np.asarray(h).item()))
        if h_start >= 100.0:
            return 0.0

        h_edges = np.arange(h_start, 100.0, 1.0)
        delta_h = np.minimum(1.0, 100.0 - h_edges)
        h_mid = h_edges + 0.5 * delta_h

        p_tot = np.atleast_1d(standard_pressure(h_mid).value)
        t_layer = np.atleast_1d(standard_temperature(h_mid).value)
        rho_layer = np.atleast_1d(standard_water_vapour_density(h_mid).value)
        e_layer = rho_layer * t_layer / 216.7
        p_dry = p_tot - e_layer

        gamma_n = np.array(
            [cls.gamma_exact(f, p_d, r_l, t_l) for p_d, r_l, t_l in zip(p_dry, rho_layer, t_layer, strict=True)]
        )

        if 10.0 <= el <= 90.0:
            # Eq. (23): cosecant law
            return float(np.sum(gamma_n * delta_h) / np.sin(np.deg2rad(el)))

        # Eqs. (24)-(25): spherical refractive ray-bending extension factor (a = 6370 km)
        a_earth = 6370.0
        p0_tot = float(standard_pressure(h_start).value)
        t0 = float(standard_temperature(h_start).value)
        rho0 = float(standard_water_vapour_density(h_start).value)
        e0 = rho0 * t0 / 216.7
        n0 = float(radio_refractive_index(p0_tot - e0, e0, t0).value)
        n_layers = radio_refractive_index(p_dry, e_layer, t_layer).value

        cos_psi_j = (n0 * (a_earth + h_start)) / (n_layers * (a_earth + h_mid)) * np.cos(np.deg2rad(el))
        cos_psi_j = np.clip(cos_psi_j, -1.0 + 1e-12, 1.0 - 1e-12)
        s = (1.0 - cos_psi_j**2) ** (-0.5)
        return float(np.sum(gamma_n * delta_h * s))

    @classmethod
    def gaseous_attenuation_inclined_path(cls, f, el, rho, P, T, h1, h2, mode="approx"):
        # P.676-1/2 §2.2 Eqs. (8)-(9) and (12)-(13b): rho is value at altitude h1 (no exp(h1/2) scaling)
        h_low, h_high = (h1, h2) if h1 <= h2 else (h2, h1)

        if mode == "approx":
            gamma0, gammaw = cls.gaseous_attenuation_approximation(f, el, rho, P, T)
        else:
            gamma0 = cls.gamma0_exact(f, P, rho, T)
            gammaw = cls.gammaw_exact(f, P, rho, T)

        e = rho * T / 216.7
        h0, hw = cls.slant_inclined_path_equivalent_height(f, P + e)

        if 10.0 <= el <= 90.0:
            h0_p = h0 * (np.exp(-h_low / h0) - np.exp(-h_high / h0))
            hw_p = hw * (1.0 - np.exp((h_low - h_high) / hw))
            return (gamma0 * h0_p + gammaw * hw_p) / np.sin(np.deg2rad(el))

        # Eqs. (12), (13a), (13b) for 0 <= el < 10 deg
        Re = 8500.0
        el_rad = np.deg2rad(el)
        cos_el = np.cos(el_rad)
        sin_el = np.sin(el_rad)
        tan_el = np.tan(el_rad)

        def F(x):
            return 1.0 / (0.661 * x + 0.339 * np.sqrt(x**2 + 5.51))

        def x_i(hi, h_eq):
            return cos_el * (
                sin_el * (tan_el**2) * np.sqrt(Re / h_eq)
                + np.sqrt((Re / h_eq) * (sin_el**2) + 2.0 * hi / h_eq + (hi**2) / (2.0 * Re * h_eq))
            )

        term_o = gamma0 * np.sqrt(h0) * (F(x_i(h_low, h0)) * np.exp(-h_low / h0) - F(x_i(h_high, h0)) * np.exp(-h_high / h0))
        term_w = gammaw * np.sqrt(hw) * (F(x_i(h_low, hw)) - F(x_i(h_high, hw)) * np.exp((h_low - h_high) / hw))
        return (np.sqrt(Re) / cos_el) * (term_o + term_w)

    @classmethod
    def zenit_water_vapour_attenuation(cls, lat, lon, p, f, V_t=None, h=None, P=None, rho=None, T=None):
        raise NotImplementedError("zenit_water_vapour_attenuation is only available in ITU-R P.676-3 and later.")


class _ITU676_1_(_ITU676_2_):
    # CCIR Rec. 676-1 (1992-03) Annex 1: Liebe (1985) reduced line base (34 O2 + 3 H2O lines, <= 350 GHz)
    _ox = load_data(dataset_dir / "676/v1_lines_oxygen.txt", skip_header=1)
    f_ox = _ox[:, 0]
    a1 = _ox[:, 1]
    a2 = _ox[:, 2]
    a3 = _ox[:, 3]
    a4 = _ox[:, 4]
    a5 = _ox[:, 5]

    _wv = load_data(dataset_dir / "676/v1_lines_water_vapour.txt", skip_header=1)
    f_wv = _wv[:, 0]
    b1 = _wv[:, 1]
    b2 = _wv[:, 2]
    b3 = _wv[:, 3]
    del _ox, _wv

    _ver_label = "P.676-1"

    def __init__(self):
        self.__version__ = 1
        self.year = 1992
        self.month = 3
        self.link = "https://www.itu.int/rec/R-REC-P.676-1-199203-S/en"

    @classmethod
    def gamma0_exact(cls, f, p, rho, T):
        # P.676-1 Annex 1 Eqs. (14)-(21)
        if np.any(f > 350):
            warnings.warn(
                f"The reduced line-by-line model in Recommendation ITU-R {cls._ver_label} "
                "Annex 1 is only recommended for frequencies up to 350 GHz.",
                RuntimeWarning,
                stacklevel=2,
            )

        theta = 300.0 / T
        e = rho * T / 216.7
        f_ox = cls.f_ox

        Si_ox = cls.a1 * p * theta**3 * np.exp(cls.a2 * (1 - theta))
        D_f_ox = cls.a3 * (p * theta**0.8 + 1.1 * e * theta)
        delta_ox = cls.a4 * p * (theta**cls.a5)

        F_i_ox = (
            f
            / f_ox
            * (
                (D_f_ox - delta_ox * (f_ox - f)) / ((f_ox - f) ** 2 + D_f_ox**2)
                + (D_f_ox - delta_ox * (f_ox + f)) / ((f_ox + f) ** 2 + D_f_ox**2)
            )
        )
        N_pp_ox = Si_ox * F_i_ox

        if p == 0:
            return 0.0
        d = 5.6e-4 * (p + 1.1 * e) * theta**0.8
        N_d_pp = (
            f
            * p
            * theta**2
            * (
                6.14e-5 / (d * (1.0 + (f / d) ** 2) * (1.0 + (f / 60.0) ** 2))
                + 1.4e-12 * (1.0 - 1.2e-5 * f**1.5) * p * theta**1.5
            )
        )
        return 0.1820 * f * (N_pp_ox.sum() + N_d_pp)

    @classmethod
    def gammaw_exact(cls, f, p, rho, T):
        # P.676-1 Annex 1 Eqs. (14)-(18) and (22)
        if np.any(f > 350):
            warnings.warn(
                f"The reduced line-by-line model in Recommendation ITU-R {cls._ver_label} "
                "Annex 1 is only recommended for frequencies up to 350 GHz.",
                RuntimeWarning,
                stacklevel=2,
            )

        theta = 300.0 / T
        e = rho * T / 216.7
        f_wv = cls.f_wv

        Si_wv = cls.b1 * e * theta**3.5 * np.exp(cls.b2 * (1 - theta))
        D_f_wv = cls.b3 * (p * theta**0.6 + 4.80 * e * theta**1.1)
        F_i_wv = f / f_wv * (D_f_wv / ((f_wv - f) ** 2 + D_f_wv**2) + D_f_wv / ((f_wv + f) ** 2 + D_f_wv**2))
        N_pp_wv = Si_wv * F_i_wv

        N_w_pp = 1.18e-8 * (p + 30.3 * e * theta**6.2) * f * e * theta**3.0 + 2.3e-10 * p * (e**1.1) * theta**2 * f**1.5
        return 0.1820 * f * (N_pp_wv.sum() + N_w_pp)


class _ITU676_0_(_ITU676_1_):
    # CCIR Rec. 676 (Düsseldorf 1990) refers directly to CCIR Report 719-3 (1990).
    # Table 1 row 1 (51.5034 GHz) has a4 = 5.60e-4 (vs 6.60e-4 in P.676-1 .doc);
    # Report 719-3 Eq. (A7)'s 10x kPa->hPa typo (1.4e-11) is kept corrected at 1.4e-12.
    _ver_label = "P.676-0"
    a4 = _ITU676_1_.a4.copy()
    a4[0] = 5.60e-4

    def __init__(self):
        self.__version__ = 0
        self.year = 1990
        self.month = 5
        self.link = "https://search.itu.int/history/HistoryDigitalCollectionDocLibrary/4.283.43.en.1011.pdf"


__model = __ITU676__()


def change_version(new_version: int) -> None:
    """
    Change the version of the ITU-R P.676 recommendation currently being used.

    This function changes the model used for the ITU-R P.676 recommendation
    to a different version.

    Parameters
    ----------
    new_version : int
        Number of the version to use. Valid values are:

        * 13: Activates recommendation ITU-R P.676-13 (2022-08) (Current version)
        * 12: Activates recommendation ITU-R P.676-12 (2019-08) (Superseded)
        * 11: Activates recommendation ITU-R P.676-11 (2016-09) (Superseded)
        * 10: Activates recommendation ITU-R P.676-10 (2013-09) (Superseded)
        * 9: Activates recommendation ITU-R P.676-9 (2012-02) (Superseded)
        * 8: Activates recommendation ITU-R P.676-8 (2009-10) (Superseded)
        * 7: Activates recommendation ITU-R P.676-7 (2007-02) (Superseded)
        * 6: Activates recommendation ITU-R P.676-6 (2005-03) (Superseded)
        * 5: Activates recommendation ITU-R P.676-5 (2001-02) (Superseded)
        * 4: Activates recommendation ITU-R P.676-4 (1999-10) (Superseded)
        * 3: Activates recommendation ITU-R P.676-3 (1997-08) (Superseded)
        * 2: Activates recommendation ITU-R P.676-2 (1995-10) (Superseded)
        * 1: Activates recommendation ITU-R P.676-1 (1992-03) (Superseded)
        * 0: Activates recommendation CCIR 676 / Report 719-3 (1990-05) (Superseded)
    """
    global __model
    __model = __ITU676__(new_version)


def get_version() -> int:
    """
    Obtain the version of the ITU-R P.676 recommendation currently being used.

    Returns
    -------
    version : int
        The version of the ITU-R P.676 recommendation being used.
    """
    return __model.__version__


def gaseous_attenuation_terrestrial_path(
    r: NumberLike,
    f: NumberLike,
    el: NumberLike,
    rho: NumberLike,
    P: NumberLike,
    T: NumberLike,
    mode: ApproximationMode = "approx",
) -> u.Quantity:
    """Estimate the attenuation of atmospheric gases on terrestrial paths.

    This function operates in two modes, ``'approx'`` and ``'exact'``:

    * ``'approx'``: a simplified approximate method to estimate gaseous
      attenuation that is applicable in the frequency range 1–350 GHz.
    * ``'exact'``: an estimate of gaseous attenuation computed by summation of
      individual absorption lines that is valid for the frequency
      range 1–1,000 GHz.

    Parameters
    ----------
    r : number or Quantity
        Path length (km).
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number or Quantity
        Elevation angle (degrees).
    rho : number or Quantity
        Water vapour density (g/m**3).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    T : number or Quantity
        Absolute temperature (K).
    mode : string, optional
        Mode for the calculation. Valid values are ``'approx'`` and
        ``'exact'``. If ``'approx'``, uses the method in Annex 2 of the
        recommendation (if any); otherwise uses the line-by-line method
        described in Annex 1. Default is ``'approx'``.

    Returns
    -------
    attenuation : Quantity
        Terrestrial path attenuation (dB).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(el)
    r = prepare_quantity(r, u.km, "Path Length")
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.gaseous_attenuation_terrestrial_path(r, f, el, rho, P, T, mode)
    return prepare_output_array(val, type_output) * u.dB


def gaseous_attenuation_slant_path(
    f: NumberLike,
    el: NumberLike,
    rho: NumberLike,
    P: NumberLike,
    T: NumberLike,
    V_t: NumberLike | None = None,
    h: NumberLike | None = None,
    mode: ApproximationMode = "approx",
    rho_mean: NumberLike | None = None,
    P_mean: NumberLike | None = None,
    T_mean: NumberLike | None = None,
) -> u.Quantity:
    """Estimate the attenuation of atmospheric gases on slant paths.

    This function operates in two modes, ``'approx'`` and ``'exact'``:

    * ``'approx'``: a simplified approximate method to estimate gaseous
      attenuation that is applicable in the frequency range 1–350 GHz.
    * ``'exact'``: an estimate of gaseous attenuation computed by summation of
      individual absorption lines that is valid for the frequency
      range 1–1,000 GHz.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number or Quantity
        Elevation angle (degrees).
    rho : number or Quantity
        Water vapour density (g/m3).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    T : number or Quantity
        Absolute temperature (K).
    V_t : number or Quantity, optional
        Integrated water vapour content (kg/m2) from local radiosonde or
        radiometric data, or obtained at the required percentage of time from
        the digital maps in Recommendation ITU-R P.836. If None, uses the
        general method to compute the wet component of gaseous attenuation.
        Default is None.
    h : number, sequence, or numpy.ndarray, optional
        Altitude of the receivers above mean sea level (km). Default is None.
    mode : string, optional
        Mode for the calculation. Valid values are ``'approx'`` and
        ``'exact'``. If ``'approx'``, uses the method in Annex 2 of the
        recommendation (if any); otherwise uses the line-by-line method
        described in Annex 1. Default is ``'approx'``.
    rho_mean : number or Quantity, optional
        Mean surface water vapour density (g/m3) for statistical gaseous
        attenuation in ITU-R P.676-13 Annex 2 Table 3. If None, defaults to
        ``rho`` (instantaneous method).
    P_mean : number or Quantity, optional
        Mean dry air surface pressure (hPa) for statistical gaseous attenuation
        in ITU-R P.676-13 Annex 2 Table 3. If None, defaults to ``P``
        (instantaneous method).
    T_mean : number or Quantity, optional
        Mean surface absolute temperature (K) for statistical gaseous
        attenuation in ITU-R P.676-13 Annex 2 Table 3. If None, defaults to
        ``T`` (instantaneous method).

    Returns
    -------
    attenuation : Quantity
        Slant path attenuation (dB).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(el)
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(prepare_input_array(el), u.deg, "Elevation angle")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure (dry air)")
    T = prepare_quantity(T, u.K, "Temperature")
    V_t = prepare_quantity(V_t, u.kg / u.m**2, "Integrated water vapour content")
    h = prepare_quantity(h, u.km, "Altitude")
    rho_mean = prepare_quantity(rho_mean, u.g / u.m**3, "Mean water vapour density")
    P_mean = prepare_quantity(P_mean, u.hPa, "Mean atmospheric pressure (dry air)")
    T_mean = prepare_quantity(T_mean, u.K, "Mean temperature")
    val = __model.gaseous_attenuation_slant_path(f, el, rho, P, T, V_t, h, mode, rho_mean, P_mean, T_mean)

    # The values of attenuation cannot be negative. The ITU models end up
    # giving out negative values for certain inputs
    val[val < 0] = 0

    return prepare_output_array(val, type_output) * u.dB


def gaseous_attenuation_inclined_path(
    f: NumberLike,
    el: NumberLike,
    rho: NumberLike,
    P: NumberLike,
    T: NumberLike,
    h1: NumberLike,
    h2: NumberLike,
    mode: ApproximationMode = "approx",
) -> u.Quantity:
    """Estimate the attenuation of atmospheric gases on inclined paths.

    Estimates gaseous attenuation on inclined paths between two stations at
    heights ``h1`` and ``h2``. This function operates in two modes,
    ``'approx'`` and ``'exact'``:

    * ``'approx'``: a simplified approximate method to estimate gaseous
      attenuation that is applicable in the frequency range 1–350 GHz.
    * ``'exact'``: an estimate of gaseous attenuation computed by summation of
      individual absorption lines that is valid for the frequency
      range 1–1,000 GHz.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    el : sequence, number or Quantity
        Elevation angle (degrees).
    rho : number or Quantity
        Water vapour density (g/m3).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    T : number or Quantity
        Absolute temperature (K).
    h1 : number or Quantity
        Height of ground station 1 (km).
    h2 : number or Quantity
        Height of ground station 2 (km).
    mode : string, optional
        Mode for the calculation. Valid values are ``'approx'`` and
        ``'exact'``. If ``'approx'``, uses the method in Annex 2 of the
        recommendation (if any); otherwise uses the line-by-line method
        described in Annex 1. Default is ``'approx'``.

    Returns
    -------
    attenuation : Quantity
        Inclined path attenuation (dB).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    f = prepare_quantity(f, u.GHz, "Frequency")
    el = prepare_quantity(el, u.deg, "Elevation angle")
    type_output = get_input_type(el)
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure")
    T = prepare_quantity(T, u.K, "Temperature")
    h1 = prepare_quantity(h1, u.km, "Height of Ground Station 1")
    h2 = prepare_quantity(h2, u.km, "Height of Ground Station 2")
    val = __model.gaseous_attenuation_inclined_path(f, el, rho, P, T, h1, h2, mode=mode)
    return prepare_output_array(val, type_output) * u.dB


def slant_inclined_path_equivalent_height(
    f: NumberLike, P: NumberLike, rho: NumberLike = 7.5, T: NumberLike = 298.15
) -> u.Quantity:
    """Compute equivalent heights for oxygen and water vapour attenuation.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity, optional
        Water vapour density (g/m3). Default is 7.5 g/m3.
    T : number or Quantity, optional
        Absolute temperature (K). Default is 298.15 K.

    Returns
    -------
    h0, hw : Quantity
        Equivalent heights for oxygen and water vapour (km).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(f)
    f = prepare_quantity(f, u.GHz, "Frequency")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure ")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")

    val = __model.slant_inclined_path_equivalent_height(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.km


def water_vapour_mass_absorption_coefficient(
    f: NumberLike, P: NumberLike, rho: NumberLike = 7.5, T: NumberLike = 288.15
) -> u.Quantity:
    """Compute the water vapour mass absorption coefficient ``K_V``.

    Computes ``K_V`` (dB / (kg/m^2)) per ITU-R P.676-13 Annex 2 Eqs. 39 and 41.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz), valid in 1–350 GHz.
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity, optional
        Water vapour density (g/m3). Default is 7.5 g/m3.
    T : number or Quantity, optional
        Absolute temperature (K). Default is 288.15 K.

    Returns
    -------
    K_V : Quantity
        Water vapour mass absorption coefficient (dB m2 / kg).

    References
    ----------
    [1] Attenuation by atmospheric gases and related effects:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(f)
    f = prepare_quantity(f, u.GHz, "Frequency")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure (dry air)")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.water_vapour_mass_absorption_coefficient(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.dB * u.m**2 / u.kg


def zenit_water_vapour_attenuation(
    lat: NumberLike,
    lon: NumberLike,
    p: NumberLike,
    f: NumberLike,
    V_t: NumberLike | None = None,
    h: NumberLike | None = None,
    P: NumberLike | None = None,
    rho: NumberLike | None = None,
    T: NumberLike | None = None,
) -> u.Quantity:
    """Compute zenith water vapour attenuation from integrated water vapour.

    Alternative method to compute zenith attenuation due to water vapour when
    the integrated water vapour content along the path, ``V_t``, is known or
    estimated from Recommendation ITU-R P.836. Available in Recommendation
    ITU-R P.676-3 and later.

    Parameters
    ----------
    lat : number, sequence, or numpy.ndarray
        Latitudes of the receiver points (deg).
    lon : number, sequence, or numpy.ndarray
        Longitudes of the receiver points (deg).
    p : number
        Percentage of the time the zenith water vapour attenuation value is
        exceeded (%).
    f : number or Quantity
        Frequency (GHz).
    V_t : number or Quantity, optional
        Integrated water vapour content along the path (kg/m2 or mm).
        If not provided, this value is estimated using Recommendation
        ITU-R P.2145 (for P.676-13) or Recommendation ITU-R P.836
        (for earlier versions). Default value is None.
    h : number, sequence, or numpy.ndarray, optional
        Altitude of the receivers above mean sea level (km). If None, uses the
        topographical altitude as described in Recommendation ITU-R P.1511.
        Default value is None.
    P : number or Quantity, optional
        Dry air atmospheric pressure (hPa), used in ITU-R P.676-13. If None,
        estimated from ITU-R P.2145 annual mean barometric surface pressure
        minus water vapour partial pressure.
    rho : number or Quantity, optional
        Surface water vapour density (g/m3), used in ITU-R P.676-13. If None,
        estimated from ITU-R P.2145 annual mean surface water vapour density.
    T : number or Quantity, optional
        Absolute surface temperature (K), used in ITU-R P.676-13. If None,
        estimated from ITU-R P.2145 annual mean surface temperature.

    Returns
    -------
    A_w : Quantity
        Zenith water vapour attenuation (dB).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(lat)
    lat = prepare_input_array(lat)
    lon = prepare_input_array(lon)
    if lon is not None:
        lon = np.mod(lon, 360)
    f = prepare_quantity(f, u.GHz, "Frequency")
    V_t = prepare_quantity(V_t, u.kg / u.m**2, "Integrated water vapour content along the path")
    h = prepare_quantity(h, u.km, "Altitude")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure (dry air)")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.zenit_water_vapour_attenuation(lat, lon, p, f, V_t=V_t, h=h, P=P, rho=rho, T=T)
    return prepare_output_array(val, type_output) * u.dB


def gammaw_approx(f: NumberLike, P: NumberLike, rho: NumberLike, T: NumberLike) -> u.Quantity:
    """Estimate specific attenuation due to water vapour (approximate method).

    Estimates the specific attenuation due to water vapour using the
    approximate method described in Annex 2.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity
        Water vapour density (g/m3).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    gamma_w : Quantity
        Water vapour specific attenuation (dB/km).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(f)
    f = prepare_quantity(f, u.GHz, "Frequency")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure ")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.gammaw_approx(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.dB / u.km


def gamma0_approx(f: NumberLike, P: NumberLike, rho: NumberLike, T: NumberLike) -> u.Quantity:
    """Estimate specific attenuation due to dry air (approximate method).

    Estimates the specific attenuation due to dry atmosphere using the
    approximate method described in Annex 2.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity
        Water vapour density (g/m3).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    gamma_0 : Quantity
        Dry atmosphere specific attenuation (dB/km).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(f)
    f = prepare_quantity(f, u.GHz, "Frequency")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.gamma0_approx(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.dB / u.km


def gammaw_exact(f: NumberLike, P: NumberLike, rho: NumberLike, T: NumberLike) -> u.Quantity:
    """Estimate specific attenuation due to water vapour (line-by-line method).

    Estimates the specific attenuation due to water vapour using the
    line-by-line method described in Annex 1 of the recommendation.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity
        Water vapour density (g/m3).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    gamma_w : Quantity
        Water vapour specific attenuation (dB/km).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(f)
    f = prepare_quantity(f, u.GHz, "Frequency")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure ")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.gammaw_exact(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.dB / u.km


def gamma0_exact(f: NumberLike, P: NumberLike, rho: NumberLike, T: NumberLike) -> u.Quantity:
    """Estimate specific attenuation due to dry air (line-by-line method).

    Estimates the specific attenuation due to dry atmosphere using the
    line-by-line method described in Annex 1 of the recommendation.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity
        Water vapour density (g/m3).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    gamma_0 : Quantity
        Dry atmosphere specific attenuation (dB/km).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    type_output = get_input_type(f)
    f = prepare_quantity(f, u.GHz, "Frequency")
    P = prepare_quantity(P, u.hPa, "Atmospheric pressure")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.gamma0_exact(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.dB / u.km


def gamma_exact(f: NumberLike, P: NumberLike, rho: NumberLike, T: NumberLike) -> u.Quantity:
    """Estimate total specific gaseous attenuation (line-by-line method).

    Estimates the total specific attenuation due to dry air and water vapour
    using the line-by-line method described in Annex 1 of the recommendation.

    Parameters
    ----------
    f : number or Quantity
        Frequency (GHz).
    P : number or Quantity
        Dry air atmospheric pressure (hPa).
    rho : number or Quantity
        Water vapour density (g/m3).
    T : number or Quantity
        Absolute temperature (K).

    Returns
    -------
    gamma : Quantity
        Specific attenuation (dB/km).

    References
    ----------
    [1] Attenuation by atmospheric gases:
    https://www.itu.int/rec/R-REC-P.676/en
    """
    f = prepare_quantity(f, u.GHz, "Frequency")
    type_output = get_input_type(f)

    P = prepare_quantity(P, u.hPa, "Atmospheric pressure ")
    rho = prepare_quantity(rho, u.g / u.m**3, "Water vapour density")
    T = prepare_quantity(T, u.K, "Temperature")
    val = __model.gamma_exact(f, P, rho, T)
    return prepare_output_array(val, type_output) * u.dB / u.km
